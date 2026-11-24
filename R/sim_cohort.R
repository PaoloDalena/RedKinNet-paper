# Synthetic cohorts for the validation and benchmarks of RedKinNet.
#
# Two pedigree models, both with exact pedigree kinship:
# - sim_population(): a closed population simulated forward over many generations, split
#   into villages with little migration, sampled densely in its last three generations
#   (genetic isolate);
# - sim_clans(): independent three-generation pedigrees ("clans"), each member sampled with
#   a given probability (low: population cohort; high: family study).
# Estimated kinship adds estimation noise to the pedigree kinship; duplicates and
# contaminated samples can be planted. Sex is coded "F"/"M".

# Kinship among the children of one generation, given the kinship among their parents.
kinship_children <- function(phi, father, mother) {
  K <- (phi[father, father, drop = FALSE] + phi[father, mother, drop = FALSE] +
        phi[mother, father, drop = FALSE] + phi[mother, mother, drop = FALSE]) / 4
  diag(K) <- (1 + phi[cbind(father, mother)]) / 2
  K
}

# Estimated kinship: pedigree kinship plus noise whose standard deviation grows with the
# kinship (variation of the realised relatedness around its pedigree expectation) and has a
# floor (estimation error). Parent-offspring pairs and self-pairs have no realised variation.
add_noise <- function(phi, fixed = FALSE, cv = 0.15, sd0 = 0.003) {
  sd <- sqrt((cv * phi * !fixed)^2 + sd0^2)
  phi + stats::rnorm(length(phi), 0, sd)
}

draw_ages <- function(generation) {
  lo <- c(18, 42, 66)[generation]
  lo + stats::runif(length(generation), 0, 26)
}

# Closed population of n_per_gen individuals per generation in n_villages villages, simulated
# for n_gen generations of monogamous couples formed within villages after migration; the
# number of children per couple is overdispersed (gamma weights with shape fertility_shape).
# The last three generations are sampled with fractions `sample_frac` (youngest first).
sim_population <- function(n_per_gen = 1000, n_gen = 12, n_villages = 3, migration = 0.05,
                           fertility_shape = 2, p_mate = 0.85, sample_frac = c(0.5, 0.5, 0.2), centre = TRUE,
                           shift = 0) {
  N <- n_per_gen
  sex <- stats::rbinom(N, 1, 0.5)
  village <- rep_len(seq_len(n_villages), N)
  phi <- diag(0.5, N)
  cross1 <- NULL
  keep <- list()
  for (t in seq_len(n_gen)) {
    moved <- stats::runif(N) < migration
    village[moved] <- sample.int(n_villages, sum(moved), replace = TRUE)
    fathers <- integer(0)
    mothers <- integer(0)
    for (v in seq_len(n_villages)) {
      males <- which(sex == 1 & village == v)
      females <- which(sex == 0 & village == v)
      n_couples <- floor(p_mate * min(length(males), length(females)))
      if (n_couples == 0) next
      fathers <- c(fathers, males[sample.int(length(males), n_couples)])
      mothers <- c(mothers, females[sample.int(length(females), n_couples)])
    }
    couple <- sample.int(length(fathers), N, replace = TRUE, prob = stats::rgamma(length(fathers), fertility_shape))
    fa <- fathers[couple]
    mo <- mothers[couple]
    new_cross1 <- (phi[fa, , drop = FALSE] + phi[mo, , drop = FALSE]) / 2
    new_cross2 <- if (is.null(cross1)) NULL else (cross1[fa, , drop = FALSE] + cross1[mo, , drop = FALSE]) / 2
    phi <- kinship_children(phi, fa, mo)
    cross1 <- new_cross1
    sex <- stats::rbinom(N, 1, 0.5)
    village <- village[mo]
    keep[[t]] <- list(phi = phi, cross1 = cross1, cross2 = new_cross2, sex = sex, village = village,
                      father = fa, mother = mo)
    if (t > 3) keep[[t - 3]] <- list()
  }

  # Generations 1, 2, 3 below are the youngest, its parents' and its grandparents' generations.
  g <- keep[c(n_gen, n_gen - 1, n_gen - 2)]
  s <- list()
  for (k in 1:3) s[[k]] <- sort(sample.int(N, round(sample_frac[k] * N)))
  block <- function(a, b) {
    if (a == b) return(g[[a]]$phi[s[[a]], s[[a]], drop = FALSE])
    if (a < b) return(g[[a]][[c("cross1", "cross2")[b - a]]][s[[a]], s[[b]], drop = FALSE])
    t(block(b, a))
  }
  K <- rbind(cbind(block(1, 1), block(1, 2), block(1, 3)),
             cbind(block(2, 1), block(2, 2), block(2, 3)),
             cbind(block(3, 1), block(3, 2), block(3, 3)))
  generation <- rep(1:3, lengths(s))
  n <- nrow(K)
  ids <- sprintf("I%05d", seq_len(n))
  dimnames(K) <- list(ids, ids)

  # Parent-offspring pairs among the sampled: children of generation k with parents in k + 1.
  po <- matrix(FALSE, n, n)
  offset <- c(0, cumsum(lengths(s)))
  for (k in 1:2) {
    for (p in c("father", "mother")) {
      parent <- g[[k]][[p]][s[[k]]]
      pos <- match(parent, s[[k + 1]])
      ok <- !is.na(pos)
      po[cbind(offset[k] + which(ok), offset[k + 1] + pos[ok])] <- TRUE
    }
  }
  po <- po | t(po)
  diag(po) <- TRUE

  # Kinship relative to the sample, as estimated from genotypes: the kinship shared by all
  # members through distant common ancestors is removed, and pairs less related than the
  # average become negative.
  if (centre) {
    background <- mean(K[upper.tri(K)])
    K <- (K - background) / (1 - background)
  }
  # `shift` moves the estimates down, as KING does in genetic isolates.
  est <- add_noise(pmax(K, 0), fixed = po) + pmin(K, 0) - shift
  est[lower.tri(est)] <- t(est)[lower.tri(est)]
  diag(est) <- 0.5

  sex_all <- village_all <- integer(0)
  for (k in 1:3) {
    sex_all <- c(sex_all, g[[k]]$sex[s[[k]]])
    village_all <- c(village_all, g[[k]]$village[s[[k]]])
  }
  samples <- data.frame(id = ids, sex = ifelse(sex_all == 1, "M", "F"), age = draw_ages(generation),
                        village = paste0("V", village_all), generation = generation,
                        call_rate = 1 - stats::rbeta(n, 1, 150), stringsAsFactors = FALSE)
  list(samples = samples, matrix = est, true = K)
}

# Kinship within one pedigree, members ordered so that parents precede their children
# (0 for an unknown parent).
kinship_pedigree <- function(father, mother) {
  n <- length(father)
  K <- matrix(0, n, n)
  for (i in seq_len(n)) {
    f <- father[i]
    m <- mother[i]
    K[i, i] <- if (f > 0 && m > 0) (1 + K[f, m]) / 2 else 0.5
    if (i > 1) {
      j <- seq_len(i - 1)
      v <- (if (f > 0) K[f, j] else 0) / 2 + (if (m > 0) K[m, j] else 0) / 2
      K[i, j] <- v
      K[j, i] <- v
    }
  }
  K
}

# One clan: a founder couple, their children, grandchildren and great-grandchildren, with
# unrelated spouses entering as founders.
sim_one_clan <- function(mean_children = 2.2, p_spouse = 0.85) {
  father <- c(0L, 0L)
  mother <- c(0L, 0L)
  sex <- c(1L, 0L)
  generation <- c(1L, 1L)
  couples <- matrix(c(1L, 2L), 1)
  for (gen in 2:4) {
    next_couples <- matrix(integer(0), 0, 2)
    for (k in seq_len(nrow(couples))) {
      n_kids <- stats::rpois(1, mean_children)
      for (kid in seq_len(n_kids)) {
        father <- c(father, couples[k, 1])
        mother <- c(mother, couples[k, 2])
        s <- stats::rbinom(1, 1, 0.5)
        sex <- c(sex, s)
        generation <- c(generation, gen)
        child <- length(father)
        if (gen < 4 && stats::runif(1) < p_spouse) {
          father <- c(father, 0L)
          mother <- c(mother, 0L)
          sex <- c(sex, 1L - s)
          generation <- c(generation, gen)
          spouse <- length(father)
          next_couples <- rbind(next_couples, if (s == 1) c(child, spouse) else c(spouse, child))
        }
      }
    }
    couples <- next_couples
    if (nrow(couples) == 0) break
  }
  list(father = father, mother = mother, sex = sex, generation = generation)
}

# Cohort of about n_target samples drawn from independent clans, each member sampled with
# probability p_sample (generations 2-4 only: the founders are too old to be sampled).
sim_clans <- function(n_target, p_sample = 0.05, mean_children = 2.2, p_spouse = 0.85) {
  ids <- character(0)
  sex <- character(0)
  age <- numeric(0)
  clan_id <- integer(0)
  pairs <- list()
  n <- 0
  clan <- 0
  while (n < n_target) {
    clan <- clan + 1
    ped <- sim_one_clan(mean_children, p_spouse)
    eligible <- which(ped$generation >= 2)
    picked <- eligible[stats::runif(length(eligible)) < p_sample]
    if (length(picked) == 0) next
    new_ids <- sprintf("C%06d_%02d", clan, picked)
    ids <- c(ids, new_ids)
    sex <- c(sex, ifelse(ped$sex[picked] == 1, "M", "F"))
    age <- c(age, draw_ages(5 - ped$generation[picked]))
    clan_id <- c(clan_id, rep(clan, length(picked)))
    n <- n + length(picked)
    if (length(picked) > 1) {
      K <- kinship_pedigree(ped$father, ped$mother)[picked, picked, drop = FALSE]
      ij <- which(upper.tri(K) & K > 0, arr.ind = TRUE)
      if (nrow(ij) > 0) {
        a <- picked[ij[, 1]]
        b <- picked[ij[, 2]]
        fixed <- ped$father[a] == b | ped$mother[a] == b | ped$father[b] == a | ped$mother[b] == a
        pairs[[length(pairs) + 1]] <- data.frame(id1 = new_ids[ij[, 1]], id2 = new_ids[ij[, 2]],
                                                 true = K[ij], fixed = fixed, stringsAsFactors = FALSE)
      }
    }
  }
  pairs <- if (length(pairs) > 0) do.call(rbind, pairs) else
    data.frame(id1 = character(0), id2 = character(0), true = numeric(0), fixed = logical(0))
  pairs$kinship <- add_noise(pairs$true, pairs$fixed)
  samples <- data.frame(id = ids, sex = sex, age = age, clan = clan_id,
                        call_rate = 1 - stats::rbeta(length(ids), 1, 150), stringsAsFactors = FALSE)
  list(samples = samples, pairs = pairs[, c("id1", "id2", "kinship", "true")])
}

# Plants duplicates (a second sample of the same individual) and contaminated samples (kinship
# raised with every other sample by a shift drawn from `shift`). Works on the matrix of
# sim_population() or on the pair table of sim_clans().
plant_anomalies <- function(cohort, n_duplicates = 0, n_contaminated = 0, shift = c(0.045, 0.06)) {
  ids <- cohort$samples$id
  dup_of <- sample(ids, n_duplicates)
  contaminated <- sample(setdiff(ids, dup_of), n_contaminated)
  dup_ids <- paste0(dup_of, "_dup")
  if (!is.null(cohort$matrix)) {
    K <- cohort$matrix
    for (c in contaminated) {
      d <- stats::runif(1, shift[1], shift[2]) + stats::rnorm(nrow(K), 0, 0.005)
      K[c, ] <- K[c, ] + d
      K[, c] <- K[c, ]
      K[c, c] <- 0.5
    }
    if (n_duplicates > 0) {
      rows <- K[dup_of, , drop = FALSE] + stats::rnorm(n_duplicates * ncol(K), 0, 0.003)
      K <- rbind(cbind(K, t(rows)), cbind(rows, diag(0.5, n_duplicates)))
      dimnames(K) <- list(c(ids, dup_ids), c(ids, dup_ids))
      for (k in seq_along(dup_of)) {
        K[dup_of[k], dup_ids[k]] <- K[dup_ids[k], dup_of[k]] <- 0.5 - abs(stats::rnorm(1, 0, 0.005))
      }
    }
    cohort$matrix <- K
  } else {
    P <- cohort$pairs
    for (c in contaminated) {
      others <- setdiff(ids, c)
      d <- stats::runif(1, shift[1], shift[2])
      base <- numeric(length(others))
      hit <- P$id1 == c | P$id2 == c
      partner <- ifelse(P$id1[hit] == c, P$id2[hit], P$id1[hit])
      base[match(partner, others)] <- P$kinship[hit]
      P <- P[!hit, ]
      P <- rbind(P, data.frame(id1 = c, id2 = others, kinship = base + d + stats::rnorm(length(others), 0, 0.005),
                               true = NA_real_))
    }
    for (k in seq_along(dup_of)) {
      hit <- P$id1 == dup_of[k] | P$id2 == dup_of[k]
      partner <- ifelse(P$id1[hit] == dup_of[k], P$id2[hit], P$id1[hit])
      P <- rbind(P, data.frame(id1 = dup_ids[k], id2 = partner, kinship = P$kinship[hit] + stats::rnorm(sum(hit), 0, 0.003),
                               true = P$true[hit]),
                 data.frame(id1 = dup_of[k], id2 = dup_ids[k], kinship = 0.5 - abs(stats::rnorm(1, 0, 0.005)), true = 0.5))
    }
    cohort$pairs <- P
  }
  extra <- cohort$samples[match(dup_of, ids), , drop = FALSE]
  extra$id <- dup_ids
  cohort$samples <- rbind(cohort$samples, extra)
  cohort$anomalies <- list(duplicates = data.frame(id = dup_of, duplicate = dup_ids, stringsAsFactors = FALSE),
                           contaminated = contaminated)
  cohort
}

# Missing values of sex and age, completely at random.
add_missing <- function(cohort, p_sex = 0.02, p_age = 0.03) {
  n <- nrow(cohort$samples)
  cohort$samples$sex[stats::runif(n) < p_sex] <- NA
  cohort$samples$age[stats::runif(n) < p_age] <- NA
  cohort
}

# Kinship network of a cohort; covariates become vertex attributes.
cohort_network <- function(cohort, threshold, exclude = NULL, check = FALSE) {
  x <- if (!is.null(cohort$matrix)) cohort$matrix else cohort$pairs[, c("id1", "id2", "kinship")]
  RedKinNet::rkn_graph_from_kinship(x, threshold = threshold, samples = cohort$samples$id, exclude = exclude,
                                    covariates = cohort$samples, check = check)
}
