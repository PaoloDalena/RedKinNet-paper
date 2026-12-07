# Figures of the paper (Figures 1-3 of the extended version; Figure 2 in one column and the kinship
# histogram of the supplement for the condensed version, whose Figure 1 is drawn in TikZ):
# Rscript scripts/make_paper_figures.R <output directory> [dpi]
# Run from the root of the repository, after the uniformity tests and the benchmarks. Latin Modern
# Roman bold, the OpenType version of the Computer Modern font of the LaTeX template (fonts/).
suppressPackageStartupMessages({
  library(RedKinNet)
  library(ggplot2)
  library(patchwork)
})
args <- commandArgs(trailingOnly = TRUE)
out <- args[1]
dpi <- if (length(args) >= 2) as.numeric(args[2]) else 600
dir.create(out, showWarnings = FALSE, recursive = TRUE)

lm <- "fonts/lmroman10-"
systemfonts::register_font("LM Roman", plain = paste0(lm, "bold.otf"), bold = paste0(lm, "bold.otf"),
                           italic = paste0(lm, "bolditalic.otf"), bolditalic = paste0(lm, "bolditalic.otf"))
font <- "LM Roman"
okabe <- c("#E69F00", "#56B4E9", "#009E73", "#999999", "#0072B2", "#D55E00", "#CC79A7", "#000000")
base <- theme_bw(base_size = 9, base_family = font) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 9),
        legend.key.size = unit(0.8, "lines"))
save_png <- function(file, plot, width, height) {
  ggsave(file.path(out, file), plot, width = width, height = height, dpi = dpi, device = ragg::agg_png)
}
methods <- c("Uniform draw" = "#009E73", "Structural rules" = "#D55E00")

# Figure 1: from kinship estimates to a selection, on the example data.
kin <- rkn_example$kinship
cuts <- data.frame(x = c(0.0442, 0.0884, 0.177, 0.354), lab = c("3rd", "2nd", "1st", "dup."))
p1a <- ggplot(kin, aes(kinship)) +
  geom_histogram(bins = 60, fill = "grey70", colour = "white", linewidth = 0.2) +
  geom_vline(data = cuts, aes(xintercept = x), linetype = 2, colour = okabe[6]) +
  geom_text(data = cuts, aes(x = x, y = Inf, label = lab), vjust = 1.5, hjust = -0.1, size = 2.8,
            colour = okabe[6], family = font) +
  scale_x_log10(breaks = c(0.02, 0.05, 0.1, 0.2, 0.5)) +
  labs(x = "Estimated kinship (log scale)", y = "Pairs", title = "(a) Kinship estimates and cut-offs") + base
chk <- rkn_check_samples(kin, "third", samples = rkn_example$samples$id)
g <- rkn_graph_from_kinship(kin, "third", samples = rkn_example$samples$id, exclude = chk$contamination$id,
                            check = FALSE)
s <- rkn_select_random(g, uniform = TRUE, seed = 1)
fam <- 38
members <- s$node_diagnostics$id[s$node_diagnostics$family_id == fam]
sub <- igraph::induced_subgraph(g, members)
set.seed(4)
xy <- igraph::layout_with_kk(sub)
nodes <- data.frame(id = igraph::V(sub)$name, x = xy[, 1], y = xy[, 2])
el <- igraph::as_edgelist(sub)
k <- kin$kinship[match(paste(pmin(el[, 1], el[, 2]), pmax(el[, 1], el[, 2])),
                       paste(pmin(kin$id1, kin$id2), pmax(kin$id1, kin$id2)))]
edges <- data.frame(x = nodes$x[match(el[, 1], nodes$id)], y = nodes$y[match(el[, 1], nodes$id)],
                    xend = nodes$x[match(el[, 2], nodes$id)], yend = nodes$y[match(el[, 2], nodes$id)],
                    degree = cut(k, c(0.0442, 0.0884, 0.177, 0.354), labels = c("3rd", "2nd", "1st")))
draw <- rkn_select_random(sub, uniform = TRUE, seed = 2)
nodes$kept <- nodes$id %in% draw$kept
nodes$p <- s$node_diagnostics$inclusion_probability[match(nodes$id, s$node_diagnostics$id)]
net <- function(title) {
  ggplot() + geom_segment(data = edges, aes(x, y, xend = xend, yend = yend, colour = degree), linewidth = 0.7) +
    scale_colour_manual(values = c("3rd" = okabe[2], "2nd" = okabe[1], "1st" = okabe[6]),
                        name = "Relationship", labels = c("3rd degree", "2nd degree", "1st degree")) +
    coord_equal() + scale_x_continuous(expand = expansion(mult = 0.15)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.14))) + labs(title = title) + base +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank(),
          panel.grid = element_blank())
}
p1b <- net("(b) A family") + geom_point(data = nodes, aes(x, y), size = 4, shape = 21, fill = "white", colour = "grey20")
p1c <- net("(c) A uniform draw") +
  geom_point(data = nodes, aes(x, y, fill = kept), size = 4, shape = 21, colour = "grey20") +
  scale_fill_manual(values = c(`TRUE` = okabe[3], `FALSE` = "white"), labels = c("Discarded", "Selected"), name = "Draw")
p1d <- net("(d) Selection probability") +
  geom_point(data = nodes, aes(x, y, fill = p), size = 4, shape = 21, colour = "grey20") +
  geom_text(data = nodes, aes(x, y, label = sprintf("%.2f", p)), size = 2.6, vjust = -1.5, family = font) +
  scale_fill_gradient(low = "white", high = okabe[3], limits = c(0, 1), breaks = c(0, 0.5, 1), name = "Probability",
                      guide = guide_colourbar(barwidth = unit(3.5, "lines")))
f1 <- p1a / (p1b | p1c | p1d) + plot_layout(heights = c(1, 2.2), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.box.just = "center",
        legend.title.position = "left", legend.title = element_text(vjust = 0.5),
        legend.justification = "center", legend.text = element_text(size = 7),
        legend.spacing.x = unit(0.3, "lines"), legend.box.spacing = unit(0.2, "lines"))
save_png("fig1_overview.png", f1, 7.5, 7.5)
# Condensed journal version: Figure 1 is drawn in TikZ, and the histogram moves to the supplement.
save_png("figS_kinship.png", p1a + labs(title = NULL), 7.5, 3)

# Figure 2: frequencies of the maximum sets in repeated selections (2,000 per family).
h <- readRDS("results/uniformity/uniformity_hits.rds")
u <- readRDS("results/uniformity/uniformity.rds")
lab_mode <- function(x) factor(ifelse(x == "uniform", "Uniform draw", "Structural rules"), names(methods))
h$mode <- lab_mode(h$mode)
u$mode <- lab_mode(u$mode)
u$scenario <- factor(u$scenario, c("family", "isolate"), c("Family studies", "Genetic isolates"))
d <- u[u$mode == "Structural rules", ]
share <- d$never_drawn / d$n_sets
pick <- c(d$family[d$scenario == "Family studies"][which.max(share[d$scenario == "Family studies"])],
          d$family[d$scenario == "Genetic isolates"][which.max(share[d$scenario == "Genetic isolates"])])
ex <- h[h$family %in% pick, ]
n_sets <- ave(ex$set, ex$family, ex$mode, FUN = length)
ex$panel <- factor(sprintf("%s, %d maximum sets", ifelse(ex$scenario == "family", "Family study", "Genetic isolate"), n_sets))
ord <- ex[ex$mode == "Structural rules", ]
rank <- ave(-ord$hits, ord$family, FUN = function(x) rank(x, ties.method = "first"))
ex$rank <- rank[match(paste(ex$family, ex$set), paste(ord$family, ord$set))]
p2a <- ggplot(ex, aes(rank, hits / expected)) +
  geom_col(data = ex[ex$mode == "Structural rules", ], aes(fill = mode), width = 0.85) +
  geom_col(data = ex[ex$mode == "Uniform draw", ], aes(fill = mode), width = 0.45) +
  geom_point(data = ex[ex$mode == "Structural rules" & ex$hits == 0, ], aes(rank, 0), shape = 4, size = 1.4,
             colour = methods[["Structural rules"]]) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey30") +
  facet_wrap(~ panel, scales = "free_x") +
  scale_fill_manual(values = methods, breaks = names(methods), name = NULL) +
  scale_x_continuous(breaks = NULL) +
  labs(x = "Maximum sets of the family, from the most to the least drawn by the structural rules",
       y = "Frequency / expected under uniformity", title = "(a) Two families") + base +
  theme(legend.position = "bottom")
p2b <- ggplot(u, aes(n_sets, never_drawn / n_sets, colour = mode)) +
  geom_line(aes(group = family), colour = "grey80") +
  geom_point(size = 1.8) +
  facet_wrap(~ scenario) +
  scale_colour_manual(values = methods, breaks = names(methods), name = NULL) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Maximum sets of the family", y = "Maximum sets never drawn", title = "(b) All 24 families") +
  base + theme(legend.position = "bottom")
save_png("fig2_uniformity.png", p2a / p2b + plot_layout(heights = c(1, 1)), 7.5, 6)
# Condensed journal version: one column (86 mm), the same panels with smaller text and marks,
# shorter labels and one shared legend.
small <- theme(text = element_text(size = 7), plot.title = element_text(size = 7.5),
               strip.text = element_text(size = 6.5), axis.text = element_text(size = 6),
               legend.text = element_text(size = 6.5), legend.key.size = unit(0.6, "lines"))
ex$panel_short <- sub(" maximum sets", " sets", ex$panel)
p2a_c <- ggplot(ex, aes(rank, hits / expected)) +
  geom_col(data = ex[ex$mode == "Structural rules", ], aes(fill = mode), width = 0.85) +
  geom_col(data = ex[ex$mode == "Uniform draw", ], aes(fill = mode), width = 0.45) +
  geom_point(data = ex[ex$mode == "Structural rules" & ex$hits == 0, ], aes(rank, 0), shape = 4, size = 0.8,
             colour = methods[["Structural rules"]]) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey30") +
  facet_wrap(~ panel_short, scales = "free_x") +
  scale_fill_manual(values = methods, breaks = names(methods), name = NULL) +
  scale_x_continuous(breaks = NULL) +
  labs(x = "Maximum sets, by frequency under the structural rules", y = "Frequency / expected",
       title = "(a) Two families") + base + small
p2b_c <- ggplot(u, aes(n_sets, never_drawn / n_sets, colour = mode)) +
  geom_line(aes(group = family), colour = "grey80") +
  geom_point(size = 1.1, show.legend = FALSE) +
  facet_wrap(~ scenario) +
  scale_colour_manual(values = methods, breaks = names(methods), name = NULL) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Maximum sets of the family", y = "Never drawn", title = "(b) All 24 families") + base + small
f2c <- p2a_c / p2b_c + plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.1, "lines"))
save_png("fig2_uniformity_column.png", f2c, 3.4, 3.6)

# Figure 3: run times on an exclusive node; the global steps re-measured with the final memory
# budget (results/bench_excl_final) replace the earlier ones.
read_dir <- function(dir) {
  rows <- list()
  for (f in list.files(dir, "[.]rds$", full.names = TRUE)) rows[[length(rows) + 1]] <- readRDS(f)$results
  do.call(rbind, rows)
}
res <- read_dir("results/bench_excl")
fin <- read_dir("results/bench_excl_final")
fin <- fin[!fin$step %in% c("network", "check_samples"), ]
key <- function(x) paste(x$scenario, x$size, x$step)
res <- rbind(res[!key(res) %in% key(fin), ], fin)
res <- res[is.na(res$error), ]
med <- aggregate(elapsed ~ scenario + size + step, res, median)
labels <- c(random_uniform = "Uniform draw", random_default = "Structural rules", criteria_default = "Criteria",
            global_sex = "Target proportion", tradeoff_sex = "Trade-off table")
med <- med[med$step %in% names(labels), ]
med$fun <- factor(labels[med$step], levels = labels)
med$scenario <- factor(med$scenario, c("biobank", "family", "isolate"), c("Population cohort", "Family study", "Genetic isolate"))
xbreaks <- function(l) if (l[2] / l[1] < 5) c(1e3, 2e3, 4e3) else 10^(3:6)
xlabels <- function(b) ifelse(b >= 1e6, paste(b / 1e6, "mln"), scales::label_comma()(b))
ylabels <- function(b) ifelse(b < 60, paste(b, "s"), ifelse(b < 3600, paste(b / 60, "min"), paste(b / 3600, "h")))
lines <- function(d, breaks) {
  ggplot(d, aes(size, elapsed, colour = fun)) + geom_line(linewidth = 0.5) + geom_point(size = 1.4) +
    scale_x_log10(breaks = xbreaks, labels = xlabels) + scale_y_log10(breaks = breaks, labels = ylabels) +
    scale_colour_manual(values = c(okabe[3], okabe[6], okabe[7], okabe[5], okabe[8]), name = NULL, drop = FALSE) + base
}
p3a <- lines(med[med$scenario == "Population cohort", ], c(0.2, 1, 10, 60, 600, 3600)) +
  labs(x = "Samples (log scale)", y = "Run time (log scale)", title = "(a) Population cohort")
p3b <- lines(med[med$scenario != "Population cohort", ], c(2, 10, 30, 120, 600)) + facet_wrap(~ scenario, scales = "free_x") +
  theme(panel.spacing = unit(1.2, "lines")) +
  labs(x = "Samples (log scale)", y = "Run time (log scale)", title = "(b) Family studies and genetic isolates")
save_png("fig3_scaling.png", (p3a | p3b) + plot_layout(widths = c(1, 1.6), guides = "collect") &
           theme(legend.position = "bottom"), 7.5, 4)
