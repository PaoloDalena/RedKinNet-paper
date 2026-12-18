# RedKinNet-paper

Scripts that reproduce the analyses of synthetic data in the paper

> Dalena P, Geremia S, Caimo A, Barbati G, d'Adamo AP. RedKinNet: exact selection of unrelated
> individuals from kinship networks, with selection uncertainty and composition targets. Preprint,
> 2026.

The method is implemented in the R package RedKinNet (<https://CRAN.R-project.org/package=RedKinNet>,
<https://github.com/PaoloDalena/RedKinNet>, <https://doi.org/10.5281/zenodo.24499855>).
This repository contains the simulation of the synthetic cohorts, the validation against integer
programming and exhaustive enumeration, the tests of uniformity, the run-time benchmarks, a
preliminary analysis of the neighbourhood structure of contaminated samples, which motivates an
extension proposed in the Discussion, and the code of the figures.

The analyses of the INGI-FVG cohort are not included in this repository. The INGI-FVG cohort is
described by Cocca et al. (2020), *European Journal of Human Genetics* 28, 435–444,
<https://doi.org/10.1038/s41431-019-0551-x>; the study was approved by the Ethics Committee of
the IRCCS Burlo Garofolo, and all participants gave written informed consent. The kinship
estimates and covariates analysed in the paper cannot be shared publicly to protect the privacy
of the participants; they are available from the corresponding author on
reasonable request, subject to approval by the IRCCS Burlo Garofolo.

## Requirements

- R (≥ 4.5).
- RedKinNet 0.1.0, from CRAN (`remotes::install_version("RedKinNet", version = "0.1.0")`, or
  `install.packages("RedKinNet")` while 0.1.0 is the current version) or from GitHub
  (`remotes::install_github("PaoloDalena/RedKinNet@v0.1.0")`).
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
| `scripts/run_bench.R` | Run time and memory of every function on one synthetic cohort (Supplementary Figure S3). |
| `scripts/summarise_bench.R` | Table of median run times. |
| `scripts/run_egonet.R` | Contamination check and local clustering coefficient of every sample of one synthetic cohort with planted anomalies, at the third degree. |
| `scripts/summarise_egonet.R` | Local clustering of contaminated samples, of samples flagged by mistake and of the other samples, by scenario (preliminary analysis behind an extension proposed in the Discussion). |
| `scripts/make_paper_figures.R` | Figure 2 and Supplementary Figures S1 and S3. |
| `results/` | Results of the runs reported in the paper. |

## Reproducing the results

**Validation** (30 cohorts: 3 scenarios × 10 replicates; up to about 20 minutes and 3 GB each):

```sh
for s in biobank family isolate; do
  for r in $(seq 1 10); do
    Rscript scripts/run_validation.R $s $r results/validation
  done
done
Rscript scripts/summarise_validation.R results/validation results/tables
```

The scenario `biobank` is the population cohort of the paper.

**Uniformity** (about 30 minutes):

```sh
Rscript scripts/run_uniformity.R results/uniformity
```

**Run times** (one core; up to about 4 hours and 2 GB per configuration):

```sh
for cfg in "biobank 1000 5" "biobank 10000 5" "biobank 100000 3" "biobank 1000000 1" \
           "family 1000 5" "family 10000 5" "family 100000 3" \
           "isolate 1000 5" "isolate 2000 5" "isolate 4000 3"; do
  set -- $cfg
  Rscript scripts/run_bench.R $1 $2 results/bench_excl $3 third
done
Rscript scripts/summarise_bench.R results/bench_excl results/tables
```

The run times of the paper were measured on an exclusive compute node (Intel Xeon Gold 6126,
2.6 GHz), one configuration after the other.

**Neighbourhood structure of contaminated samples** (70 new cohorts with seeds different from
those of the validation; seconds each, a few minutes in all):

```sh
for r in $(seq 1 50); do Rscript scripts/run_egonet.R biobank $r results/egonet; done
for r in $(seq 1 10); do Rscript scripts/run_egonet.R family $r results/egonet; done
for r in $(seq 1 10); do Rscript scripts/run_egonet.R isolate $r results/egonet; done
Rscript scripts/summarise_egonet.R results/egonet
```

The values reported for the INGI-FVG cohort are not reproducible from this repository.

**Figures**:

```sh
Rscript scripts/make_paper_figures.R figures 600
```

Figure 2 (`fig2_uniformity_column.png`) reads `results/uniformity`; Supplementary Figure S1
(`figS_kinship.png`) shows the distribution of the estimated kinship in the synthetic cohort
`rkn_example` shipped with RedKinNet; Supplementary Figure S3 (`fig3_scaling.png`) reads the run
times in `results/bench_excl` and `results/bench_excl_final`. Figure 1 is drawn in TikZ in the
manuscript. The script also writes `fig1_overview.png` and `fig2_uniformity.png`, the
corresponding figures of a longer version of the manuscript.

## Results and package versions

| Directory | Content | RedKinNet |
|---|---|---|
| `results/validation` | One file per cohort | 0.1.0 |
| `results/tables` | Summary of the validation | 0.1.0 |
| `results/uniformity` | Frequencies of the maximum sets and tests of uniformity | 0.1.0 |
| `results/egonet` | Contamination flags and local clustering coefficients, one file per cohort | 0.1.0 |
| `results/bench_excl` | Run times and memory of every configuration | development version preceding 0.1.0 |
| `results/bench_excl_final` | Run times of the global steps of the three largest configurations, re-measured with the final memory budget of the dynamic programme; they replace the corresponding rows of `results/bench_excl` | development version preceding 0.1.0 |

The validation, the uniformity tests and the neighbourhood analysis were run with RedKinNet 0.1.0,
R 4.5.3 and igraph 2.3.4.
The run times were measured with development versions that, for the steps shown in Figure 3,
run the same code as version 0.1.0. Version 0.1.0 changed the default of `rkn_select_random()`
to the uniform draw, which the scripts set explicitly, and bounded the run time of the default
resolution of numeric covariates, which none of these steps uses. Re-running the benchmarks with
version 0.1.0 is therefore expected to give the same run times up to measurement noise.

## Licence

The code is released under the MIT licence (see [LICENSE](LICENSE)).
