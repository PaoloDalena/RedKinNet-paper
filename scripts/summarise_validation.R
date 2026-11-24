# Summary of the validation results: Rscript summarise_validation.R <results directory>
# <output directory>. Writes one table per check, by scenario and threshold.
args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

files <- list.files(in_dir, pattern = "^validation_.*\\.rds$", full.names = TRUE)
sel <- list()
glob <- list()
cnt <- list()
anom <- list()
fam <- list()
for (f in files) {
  r <- readRDS(f)
  for (th in c("first", "second", "third")) {
    x <- r[[th]]
    key <- data.frame(scenario = r$scenario, replicate = r$replicate, threshold = th)
    s <- x$selections
    if (!"error" %in% names(s)) s$error <- NA_character_
    sel[[length(sel) + 1]] <- cbind(key[rep(1, nrow(s)), ], s)
    g <- x$global
    glob[[length(glob) + 1]] <- cbind(key[rep(1, nrow(g)), ], g[, intersect(names(g), c("target", "ilp_min", "ilp_max", "rkn_min", "rkn_max", "distance", "expected_if_contiguous", "exact", "error")), drop = FALSE])
    if (!is.null(x$family_checks$counts)) cnt[[length(cnt) + 1]] <- cbind(key[rep(1, nrow(x$family_checks$counts)), ], x$family_checks$counts)
    cs <- x$families
    fam[[length(fam) + 1]] <- cbind(key, n = sum(cs), families = length(cs), in_families = sum(cs[cs > 1]), largest = max(cs))
  }
  anom[[length(anom) + 1]] <- cbind(data.frame(scenario = r$scenario, replicate = r$replicate), r$anomalies)
}
bind <- function(x) {
  cols <- character(0)
  for (d in x) cols <- union(cols, names(d))
  for (k in seq_along(x)) for (cn in setdiff(cols, names(x[[k]]))) x[[k]][[cn]] <- NA
  do.call(rbind, x)
}
sel <- bind(sel)
glob <- bind(glob)
if (is.null(glob$error)) glob$error <- NA_character_
cnt <- bind(cnt)
anom <- bind(anom)
fam <- bind(fam)

by_cell <- split(seq_len(nrow(sel)), paste(sel$scenario, sel$threshold))
validity <- data.frame()
for (k in names(by_cell)) {
  s <- sel[by_cell[[k]], ]
  ok <- is.na(s$error)
  validity <- rbind(validity, data.frame(
    scenario = s$scenario[1], threshold = s$threshold[1], selections = nrow(s), errors = sum(!ok),
    maximum = sum(s$size[ok] == s$alpha[ok]), unrelated = sum(s$independent[ok])))
}
structure_tab <- stats::aggregate(cbind(n, families, in_families, largest) ~ scenario + threshold, fam, median)
times <- stats::aggregate(seconds ~ scenario + threshold + method, sel[is.na(sel$error), ], stats::median)
cnt$families <- 1
cnt$identical <- cnt$n_enum == cnt$n_rkn
counts <- stats::aggregate(cbind(families, identical) ~ scenario + threshold, cnt, sum)
counts$max_abs_diff_p <- stats::aggregate(max_abs_diff_p ~ scenario + threshold, cnt, max)$max_abs_diff_p
global_ok <- glob[is.na(glob$error), ]
global_ok$cases <- 1
global_ok$range_matches <- global_ok$ilp_min == global_ok$rkn_min & global_ok$ilp_max == global_ok$rkn_max
global_ok$optimal <- abs(global_ok$distance - global_ok$expected_if_contiguous) < 1e-9
global_tab <- stats::aggregate(cbind(cases, range_matches, optimal, exact) ~ scenario + threshold + target, global_ok, sum)
anomalies_tab <- stats::aggregate(. ~ scenario, anom[, setdiff(names(anom), "replicate")], sum)

out <- list(validity = validity, structure = structure_tab, times = times, counts = counts, global = global_tab,
            anomalies = anomalies_tab, global_errors = glob[!is.na(glob$error), ], selection_errors = sel[!is.na(sel$error), ])
saveRDS(out, file.path(out_dir, "validation_summary.rds"))
for (nm in c("validity", "structure", "counts", "global", "anomalies")) {
  cat("\n==", nm, "\n")
  print(out[[nm]], row.names = FALSE)
}
cat("\n== median seconds by method\n")
print(stats::reshape(times, idvar = c("scenario", "threshold"), timevar = "method", direction = "wide"), row.names = FALSE)
