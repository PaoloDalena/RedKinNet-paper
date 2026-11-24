# RedKinNet-paper

Scripts that reproduce the analyses of synthetic data in the paper

> Dalena P, Geremia S, Caimo A, Barbati G, d'Adamo AP. RedKinNet: exact, uncertainty-aware and
> composition-aware selection of unrelated individuals from kinship networks. Preprint, 2026.

The method is implemented in the R package RedKinNet
(<https://github.com/PaoloDalena/RedKinNet>, <https://doi.org/10.5281/zenodo.24499855>).
This repository contains the simulation of the synthetic cohorts, the validation against integer
programming and exhaustive enumeration, the tests of uniformity, the run-time benchmarks and the
code of Figures 1–3.

The analyses of the INGI-FVG cohort are not included: its genotypes and covariates cannot be
shared, and access conditions are described by Cocca et al. (2020), *European Journal of Human
Genetics* 28, 435–444, <https://doi.org/10.1038/s41431-019-0551-x>.

## Requirements

- R (≥ 4.5).
- RedKinNet 0.1.0: `remotes::install_github("PaoloDalena/RedKinNet@v0.1.0")`.
- igraph and lpSolve (simulation and validation); ggplot2, patchwork, scales, ragg and
  systemfonts (figures).
- For the figures, the Latin Modern Roman fonts (see [fonts/README.md](fonts/README.md)).

All scripts are run from the root of the repository with `Rscript`, one process per job, and
write their results as `.rds` files.

## Contents

| Path | Content |
|---|---|
| `R/sim_cohort.R` | Synthetic cohorts: population cohorts and family studies (independent three-generation pedigrees), and genetic isolates (a closed population simulated forward over many generations), with exact pedigree kinship plus estimation noise, and planted duplicates and contaminated samples. |
| `R/validate.R` | Independent checks: maximum size and extreme compositions by integer programming, exhaustive enumeration of the maximum sets of small families. |
| `scripts/run_validation.R` | Validation of one synthetic cohort at the three thresholds. |
| `scripts/summarise_validation.R` | Tables of the validation, by scenario and threshold. |
| `scripts/run_uniformity.R` | Frequencies of the maximum sets of 24 families over 2,000 repeated selections (Figure 2). |
| `scripts/run_bench.R` | Run time and memory of every function on one synthetic cohort (Figure 3). |
| `scripts/summarise_bench.R` | Table of median run times. |
| `scripts/make_paper_figures.R` | Figures 1–3. |
| `results/` | Results of the runs reported in the paper. |

## Reproducing the results

**Validation** (30 cohorts: 3 scenarios × 10 replicates; up to about 2 hours and 8 GB each):

```sh
for s in biobank family isolate; do
  for r in $(seq 1 10); do
    Rscript scripts/run_validation.R $s $r results/validation
  done
done
Rscript scripts/summarise_validation.R results/validation results/tables
```

The scenario `biobank` is the population cohort of the paper.

**Uniformity** (about 15 minutes):

```sh
Rscript scripts/run_uniformity.R results/uniformity
```

**Run times** (one core; up to about 4 hours and 2 GB per configuration):

```sh
for cfg in "biobank 1000 5" "biobank 10000 5" "biobank 100000 3" "biobank 1000000 1" \
           "family 1000 5" "family 10000 5" "family 100000 3" \
           "isolate 1000 5" "isolate 2000 5" "isolate 4000 3"; do
  set -- $cfg
  Rscript scripts/run_bench.R $1 $2 results/bench $3 third
done
Rscript scripts/summarise_bench.R results/bench results/tables
```

The run times of the paper were measured on an exclusive compute node (Intel Xeon Gold 6126,
2.6 GHz), one configuration after the other.

**Figures**:

```sh
Rscript scripts/make_paper_figures.R figures 600
```

Figure 1 uses the synthetic cohort `rkn_example` shipped with RedKinNet; Figures 2 and 3 read
`results/uniformity` and the run times in `results/`.

## Licence

The code is released under the MIT licence (see [LICENSE](LICENSE)).
