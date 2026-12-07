# Summary of the neighbourhood structure of contaminated samples (preliminary analysis, Discussion):
# Rscript summarise_egonet.R <results directory>. Run from the root of the repository.
args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], pattern = "^egonet_(biobank|family|isolate)_[0-9]+\\.rds$", full.names = TRUE)
rows <- vector("list", length(files))
for (k in seq_along(files)) {
  r <- readRDS(files[k])
  rows[[k]] <- cbind(scenario = r$scenario, replicate = r$replicate, r$samples)
}
d <- do.call(rbind, rows)
cat("Cohorts per scenario:\n")
print(table(unique(d[, c("scenario", "replicate")])$scenario))
cat("Versions:", paste(readRDS(files[1])$versions, collapse = " | "), "\n\n")

range_text <- function(v) if (length(v)) sprintf("%.3f-%.3f", min(v), max(v)) else "-"
out <- NULL
for (s in c("biobank", "family", "isolate")) {
  x <- d[d$scenario == s, ]
  cont <- x$group == "contaminated"
  false_flag <- x$group == "false flag"
  other <- x$group == "other" & !is.na(x$clustering)
  out <- rbind(out, data.frame(
    scenario = s,
    contaminated_flagged = sprintf("%d/%d", sum(cont & x$flagged), sum(cont)),
    clustering_contaminated = range_text(x$clustering[cont]),
    false_flags = sum(false_flag),
    relatives_false_flags = range_text(x$n_relatives[false_flag]),
    clustering_false_flags = range_text(x$clustering[false_flag]),
    clustering_other_p05 = round(stats::quantile(x$clustering[other], 0.05), 2),
    clustering_other_median = round(stats::median(x$clustering[other]), 2),
    flagged_contaminated_kept_c02 = sum(cont & x$flagged & x$clustering < 0.2),
    false_flags_left_c02 = sum(false_flag & x$clustering < 0.2)))
}
print(out, row.names = FALSE)

missed <- d[d$group == "contaminated" & !d$flagged, c("scenario", "replicate", "n_relatives", "z_relatives",
                                                       "z_kinship", "clustering")]
cat("\nContaminated samples missed by the current rule:\n")
print(missed, row.names = FALSE)
