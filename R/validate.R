# Independent checks of the selections of RedKinNet on synthetic cohorts.
# Integer programmes use one constraint per maximal clique of the network (stronger than one
# per edge) and are solved with lp_solve (lpSolve).

clique_constraints <- function(g) {
  cl <- igraph::max_cliques(g, min = 2)
  if (length(cl) == 0) return(NULL)
  rows <- rep(seq_along(cl), lengths(cl))
  cols <- integer(0)
  for (k in seq_along(cl)) cols <- c(cols, as.integer(cl[[k]]))
  list(mat = cbind(rows, cols, 1), n = length(cl))
}

# Maximum size of an unrelated subset of the whole network.
ilp_alpha <- function(g) {
  n <- igraph::vcount(g)
  cc <- clique_constraints(g)
  if (is.null(cc)) return(n)
  sol <- lpSolve::lp("max", rep(1, n), dense.const = cc$mat, const.dir = rep("<=", cc$n),
                     const.rhs = rep(1, cc$n), all.bin = TRUE)
  if (sol$status != 0) stop("ILP failed")
  sol$objval
}

# Largest or smallest total of w among the maximum sets of the network: lexicographic weights
# B + w (or B - w), with B larger than any total, rank the subsets by size first and by the
# total of w second, with no equality constraint (which makes the relaxation weak).
ilp_extreme_total <- function(g, w, direction = c("max", "min")) {
  direction <- match.arg(direction)
  n <- igraph::vcount(g)
  B <- sum(abs(w)) + 1
  obj <- if (direction == "max") B + w else B - w
  cc <- clique_constraints(g)
  x <- if (is.null(cc)) rep(1, n) else {
    sol <- lpSolve::lp("max", obj, dense.const = cc$mat, const.dir = rep("<=", cc$n),
                       const.rhs = rep(1, cc$n), all.bin = TRUE)
    if (sol$status != 0) stop("ILP failed")
    sol$solution
  }
  c(size = sum(x), total = sum(w * x))
}

independent <- function(g, kept) {
  igraph::ecount(igraph::induced_subgraph(g, kept)) == 0
}

# All maximum sets of a small graph, as a logical matrix (members x sets).
enumerate_maximum <- function(g) {
  sets <- igraph::largest_ivs(g)
  n <- igraph::vcount(g)
  out <- matrix(FALSE, n, length(sets))
  for (k in seq_along(sets)) out[as.integer(sets[[k]]), k] <- TRUE
  out
}

# Selections of one network and their checks against the integer programme.
check_selections <- function(g, seed = 1) {
  alpha <- ilp_alpha(g)
  crit <- RedKinNet::rkn_criterion_cutoff("call_rate", 0.99, prefer = "above")
  runs <- list(
    default = function() RedKinNet::rkn_select_random(g, uniform = FALSE, seed = seed),
    uniform = function() RedKinNet::rkn_select_random(g, uniform = TRUE, seed = seed),
    criteria = function() RedKinNet::rkn_select_criteria(g, crit, seed = seed),
    optimal = function() RedKinNet::rkn_select_criteria(g, crit, optimal = TRUE, seed = seed),
    global_sex = function() RedKinNet::rkn_select_global(g, "sex", c(F = 0.5), seed = seed),
    global_age = function() RedKinNet::rkn_select_global(g, "age", 50, seed = seed)
  )
  out <- list()
  for (nm in names(runs)) {
    t0 <- proc.time()[[3]]
    sel <- tryCatch(runs[[nm]](), error = function(e) conditionMessage(e))
    failed <- is.character(sel)
    out[[nm]] <- data.frame(method = nm, size = if (failed) NA else length(sel$kept), alpha = alpha,
                            independent = if (failed) NA else independent(g, sel$kept),
                            seconds = proc.time()[[3]] - t0, error = if (failed) sel else NA_character_)
  }
  do.call(rbind, out)
}

# Global composition at the largest size, for a target proportion of women and a target mean
# age (ages on the grid of the resolution used by the search), in a network without missing
# values. The smallest and largest totals among the maximum sets, found by integer programming,
# must match the range of rkn_tradeoff() at no loss, and the total selected by
# rkn_select_global() must be the closest to the target: the nearest end of the range for a
# target outside it, otherwise within half a unit when every total in the range is reachable.
check_global <- function(g, seed = 1) {
  alpha <- ilp_alpha(g)
  one <- function(label, covariate, target, w, scale, offset) {
    lo <- ilp_extreme_total(g, w, "min")
    hi <- ilp_extreme_total(g, w, "max")
    tr <- RedKinNet::rkn_tradeoff(g, covariate, target, max_loss = 0)
    sel <- RedKinNet::rkn_select_global(g, covariate, target, seed = seed)
    kept <- igraph::V(g)$name %in% sel$kept
    goal <- (unname(target) - offset) / scale * alpha
    chosen <- sum(w[kept])
    expected <- if (goal < lo[["total"]]) lo[["total"]] - goal else if (goal > hi[["total"]]) goal - hi[["total"]] else
      abs(goal - round(goal))
    data.frame(target = label, alpha = alpha, size = sum(kept), ilp_min = lo[["total"]], ilp_max = hi[["total"]],
               rkn_min = round((tr[1, 5] - offset) / scale * alpha, 6), rkn_max = round((tr[1, 6] - offset) / scale * alpha, 6),
               chosen = chosen, distance = abs(chosen - goal), expected_if_contiguous = expected,
               exact = sel$global$exact)
  }
  sex <- as.numeric(igraph::V(g)$sex == "F")
  age <- igraph::V(g)$age
  res <- tryCatch(RedKinNet::rkn_select_global(g, "age", 50, seed = seed)$global$resolution, error = function(e) 1)
  steps <- round((age - min(age)) / res)
  safe <- function(label, ...) {
    tryCatch(one(label, ...), error = function(e) data.frame(target = label, error = conditionMessage(e)))
  }
  rbind_fill(list(safe("sex 0.5", "sex", c(F = 0.5), sex, 1, 0),
                  safe("age 50", "age", 50, steps, res, min(age))))
}

# Number of maximum sets and inclusion probabilities of the small families against
# enumeration; uniformity of repeated uniform draws (and of the default rules) by a chi-square
# test over the maximum sets of families with few of them.
check_families <- function(g, max_members = 20, max_sets = 30, n_test = 10, n_draws = 2000) {
  sel <- tryCatch(RedKinNet::rkn_select_random(g, uniform = TRUE, seed = 1), error = function(e) NULL)
  if (is.null(sel)) return(list(counts = NULL, uniformity = NULL, error = TRUE))
  fs <- sel$family_summary
  nd <- sel$node_diagnostics
  comp <- igraph::components(g)
  counts <- list()
  tests <- list()
  candidates <- which(fs$family_size > 1 & fs$family_size <= max_members)
  for (f in candidates) {
    members <- nd$id[nd$family_id == f]
    sub <- igraph::induced_subgraph(g, members)
    sets <- enumerate_maximum(sub)
    p_enum <- rowMeans(sets)
    p_rkn <- nd$inclusion_probability[match(igraph::V(sub)$name, nd$id)]
    counts[[length(counts) + 1]] <- data.frame(family_size = fs$family_size[f], n_enum = ncol(sets),
                                               n_rkn = fs$n_max_sets[f], max_abs_diff_p = max(abs(p_enum - p_rkn)))
  }
  counts <- if (length(counts) > 0) do.call(rbind, counts) else NULL
  testable <- candidates[fs$n_max_sets[candidates] >= 2 & fs$n_max_sets[candidates] <= max_sets]
  for (f in utils::head(testable, n_test)) {
    members <- nd$id[nd$family_id == f]
    sub <- igraph::induced_subgraph(g, members)
    sets <- enumerate_maximum(sub)
    keys <- set_keys(sets)
    for (mode in c("uniform", "default")) {
      hits <- integer(ncol(sets))
      for (s in seq_len(n_draws)) {
        kept <- RedKinNet::rkn_select_random(sub, uniform = mode == "uniform", seed = s, diagnostics = FALSE)$kept
        key <- paste(sort(match(kept, igraph::V(sub)$name)), collapse = "-")
        hits[match(key, keys)] <- hits[match(key, keys)] + 1L
      }
      p <- stats::chisq.test(hits, p = rep(1 / length(hits), length(hits)))$p.value
      tests[[length(tests) + 1]] <- data.frame(family_size = length(members), n_sets = ncol(sets), mode = mode,
                                               p_value = p, never_drawn = sum(hits == 0))
    }
  }
  list(counts = counts, uniformity = if (length(tests) > 0) do.call(rbind, tests) else NULL)
}

set_keys <- function(sets) {
  keys <- character(ncol(sets))
  for (k in seq_len(ncol(sets))) keys[k] <- paste(which(sets[, k]), collapse = "-")
  keys
}

# Planted anomalies against the flags of rkn_check_samples().
check_anomalies <- function(cohort, threshold = "third") {
  x <- if (!is.null(cohort$matrix)) cohort$matrix else cohort$pairs[, c("id1", "id2", "kinship")]
  chk <- RedKinNet::rkn_check_samples(x, threshold, samples = if (is.null(cohort$matrix)) cohort$samples$id)
  planted <- cohort$anomalies
  dup_pairs <- paste(pmin(chk$duplicates$id1, chk$duplicates$id2), pmax(chk$duplicates$id1, chk$duplicates$id2))
  planted_pairs <- paste(pmin(planted$duplicates$id, planted$duplicates$duplicate),
                         pmax(planted$duplicates$id, planted$duplicates$duplicate))
  data.frame(contaminated_planted = length(planted$contaminated),
             contaminated_flagged = sum(planted$contaminated %in% chk$contamination$id),
             false_contamination = sum(!chk$contamination$id %in% planted$contaminated),
             duplicates_planted = length(planted_pairs),
             duplicates_found = sum(planted_pairs %in% dup_pairs),
             other_pairs_above_duplicate_cutoff = sum(!dup_pairs %in% planted_pairs))
}

# Row-binds data frames with different columns, filling the missing ones with NA.
rbind_fill <- function(dfs) {
  cols <- unique(unlist(column_names(dfs)))
  for (k in seq_along(dfs)) for (cn in setdiff(cols, names(dfs[[k]]))) dfs[[k]][[cn]] <- NA
  do.call(rbind, dfs)
}

column_names <- function(dfs) {
  out <- vector("list", length(dfs))
  for (k in seq_along(dfs)) out[[k]] <- names(dfs[[k]])
  out
}
