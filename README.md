# Bayesian Adaptive Sampling for Soil Microbiomes

R code, data and figures for the paper
*"We're only in it for the information: A framework for Bayesian adaptive sampling in soil microbiomes."*

A data-driven approach for deciding where to sample soils next.

> [!IMPORTANT]
> **Work in Progress** — this repository accompanies a manuscript in submission/review. Files may still change.

---

## Overview

This project advocates a shift in soil microbiome sampling from static spatial coverage to a dynamic philosophy of *information discovery*. We propose a Bayesian Adaptive Sampling (BAS) framework that reframes sampling as a sequential decision-making process. Each iteration selects the next batch of sites by optimizing a weighted acquisition function

`a(x) = W_rich · μ_rich(x) + W_uniq · μ_uniq(x) + W_unc · σ(x)`

that combines

- predicted **richness**,
- predicted **uniqueness** — the *novelty* of a site, i.e. the number of taxa recorded there that have not been recorded at any other site sampled so far (the presence/absence counterpart of LCBD, recomputed after every batch from observed data only), and
- the prediction **uncertainty** of the richness model.

The surrogate model that produces these quantities is interchangeable. In the paper, regression kriging with an automatically fitted variogram is used at the local scale (Case 1) and Quantile Regression Forests at the global scale (Case 2).

| Strategy | Description |
|---|---|
| **BAS** | Adaptive sampling using environmental covariates + spatial coordinates |
| **Random** | Random (non-adaptive) baseline |
| **Oracle** | Greedy selection with full knowledge of the community table — a theoretical upper bound |

---

## Repository layout

```
BAS_publication/
├── analysis/          # working directory: scripts + every file they read or write
│   ├── bas_core.R     # shared engine: novelty, regression kriging, QRF, Oracle, pilot draws
│   ├── plot_curves.R  # shared figure code for Fig. 2 and Fig. 3
│   ├── 01–09_*.R      # main analyses (run in numeric order; see below)
│   ├── 10–14_*.R      # additional analyses for the revised manuscript (R1)
│   ├── *.csv          # local dataset (Shigyo et al. 2022)
│   └── *.rds          # derived objects (regenerable; see "Data")
├── results/           # simulation outputs used for the figures and tables
├── figures/
│   ├── main/          # main figures (see "Figure numbering in the revised manuscript")
│   └── supplementary/ # supplementary figures; revision_R1/ holds the two figures added in revision
├── LICENSE            # MIT (code)
└── DATA_LICENSE.md    # CC BY 4.0 (data; see "Data")
```

---

## Scripts

All scripts assume the working directory is `analysis/` and read/write files by bare name.
Weights are passed through environment variables (`BAS_WEIGHTS`, `BAS_WEIGHTS_LOCAL`, `BAS_WEIGHTS_GLOBAL`) and default to the values used in the paper: **(0.4, 0.2, 0.4)** locally and **(0.2, 0.6, 0.2)** globally, chosen by the grid searches (05, 07).

**Tuning and evaluation use disjoint pilot sets.** Pilot sets are generated from `seed = 123 + sim`. The grid searches use sims 1–50 (local) and 1–10 (global); the main simulations (01, 03, 04) use sims 51–150 and 11–110 (`SIM_OFFSET`). 01 and 03 also run a sensitivity arm with equal weights (1/3, 1/3, 1/3), plotted by 09 (Fig. S5).

With fewer than 10 training sites the kriging engine uses a fixed exponential variogram (partial sill = variance of the training response, range = median pairwise distance among the training sites) instead of an automatically fitted variogram, because `automap::autofitVariogram` crashed the R session on some 5-point pilot sets (`MIN_AUTOFIT` and `SMALL_N_RULE` in `bas_core.R`).

The figure numbers in this table are those of the submitted version, which the script and file names follow; see "Figure numbering in the revised manuscript" below.

| Script | Produces | Figure |
|---|---|---|
| `01_BAS_simulation_Fig2AB.R` | Case 1 (local catchment, N = 53, regression kriging via `gstat` + `automap`) — BAS vs Random vs Oracle, 100 simulations → `simulation_results_Fig2AB.rds` | Fig. 2A–B |
| `02_BAS_Precompute_GlobalFungi.R` | `K_GlobalFungi.rds` (5000 × 5000 Hellinger kernel, not needed by v3 but kept for the LCBD comparison) and `comm_pa_sp_GlobalFungi.rds` (sparse presence/absence) — run once | — |
| `03_BAS_simulation_Fig3AB.R` | Case 2 (GlobalFungi, N = 5000, Quantile Regression Forest via `ranger`, 200 trees) — BAS vs Random vs Oracle, 100 simulations → `simulation_results_Fig3AB.rds` | Fig. 3A–B |
| `04_BAS_plot_Fig4.R` | Cumulative discovery of range-restricted taxa (local: ASVs at ≤ 2 of 53 sites; global: SHs at ≤ 5 of 5,000 sites) and the share of sampled sites south of 20°N, BAS vs Random vs Oracle, 100 simulations → `fig4_trajectories.rds` | Fig. 4A–C |
| `05_BAS_WeightGridSearch_local.R` | 66-point grid over (W_rich, W_uniq, W_unc), local dataset, 50 simulations each → `gridsearch_results_local.rds` | — |
| `06_plot_WeightGridSearch.R` | Ternary plots of 05 and 07 | Fig. S1, S2 |
| `07_BAS_WeightGridSearch_GlobalFungi.R` | Same grid on GlobalFungi (10 simulations, 100 trees — reduced for run time) → `gridsearch_results_global.rds` | — |
| `08_BAS_SpatialTrajectory_Fig2_Fig3.R` | Snapshots / animations of where BAS samples over time | Fig. S3, S4 |
| `09_plot_FigS5_equal_weights.R` | Tuned vs equal weights on the evaluation runs of 01 and 03 | Fig. S5 |

### Run order

```r
setwd("<path>/BAS_publication/analysis")
source("01_BAS_simulation_Fig2AB.R")        # ~2 min on 6 cores
source("02_BAS_Precompute_GlobalFungi.R")   # once; needs comm_hel_GlobalFungi.rds (included)
source("03_BAS_simulation_Fig3AB.R")        # ~12 min on 10 cores
source("04_BAS_plot_Fig4.R")                 # ~12 min on 10 cores
source("05_BAS_WeightGridSearch_local.R")   # ~15 min on 6 cores
source("07_BAS_WeightGridSearch_GlobalFungi.R")   # ~55 min on 8 cores
source("06_plot_WeightGridSearch.R")
source("08_BAS_SpatialTrajectory_Fig2_Fig3.R")
source("09_plot_FigS5_equal_weights.R")
```

> [!NOTE]
> If your R is linked to a multithreaded BLAS (OpenBLAS, MKL), set `OPENBLAS_NUM_THREADS=1` / `OMP_NUM_THREADS=1` in the environment **before** starting R. Scripts `01`, `03`, `04`, `05`, `07` and `10` spawn PSOCK worker processes, and each worker otherwise reserves several GB of virtual memory for BLAS thread buffers.

### Additional analyses for the revised manuscript (R1)

Scripts 10–14 were added in revision. They re-run the evaluation campaigns of 01 and 03 with the same pilot sets, engines and weights, and store the order in which sites were selected, so that further summaries can be computed without new simulations. `bas_core.R` gained one optional argument (`min_node`, the minimum node size of the QRF engine); its default leaves the behaviour of 01–09 unchanged.

| Script | Produces | Figure / table (revised manuscript) |
|---|---|---|
| `10_revision_trajectories.R` | Site-selection trajectories on the evaluation pilot sets. Local: BAS (regression kriging, tuned weights), BAS with weights (0.2, 0.4, 0.4), BAS with a QRF engine (covariates pH, WC, X, Y; minimum node size 1, and the ranger default of 5), Random, Oracle. Global: BAS, Random, Oracle. Also the rank correlation between predicted and observed richness at successive training-set sizes → `revision_trajectories_local.rds`, `revision_trajectories_global.rds` | — |
| `11_revision_summaries.R` | Range-restricted taxa at several occupancy thresholds, Case 1 with alternative weights and engine, predictive skill of the richness model, share of manipulated-plot samples among the selected sites → `revision_summary.rds`, `FigS_Case1_EngineWeights.*`, `FigS_RangeRestrictedThresholds.*` | Fig. S4, S5 |
| `12_revision_main_trajectory_figs.R` | Static spatial-trajectory figures for the main text (same campaigns as 08, seed 42; layout only differs) → `Fig3_SpatialTrajectory_local.*`, `Fig5_SpatialTrajectory_global.*` | Fig. 3, 5 |
| `13_revision_numbers.R` | Numbers quoted in the revised manuscript → `revision_numbers.json` | — |
| `14_revision_occupancy_classes.R` | Taxa found by BAS and by random selection in non-overlapping occupancy classes (number of sites at which a taxon was recorded), and by read support in the local dataset → `revision_occupancy_classes.json` | Table S1 |

```r
source("10_revision_trajectories.R")          # ~25 min on 6 cores (N_WORKERS); N_SIM=6 gives a quick check
source("11_revision_summaries.R")             # ~1 min
source("12_revision_main_trajectory_figs.R")  # ~2 min
source("13_revision_numbers.R")               # < 1 min
source("14_revision_occupancy_classes.R")     # < 1 min
```

On the platform used for the paper (Windows 11, R 4.5.2) the BAS trajectories stored by 10 reproduce the cumulative richness of 01 and 03 exactly, and repeated runs give identical trajectories. On another platform (macOS) the Random and Oracle arms were identical and the BAS arms differed by less than 0.3%.

### Figure numbering in the revised manuscript

Two supplementary figures were moved to the main text in revision. Script and file names keep the numbering of the submitted version.

| Revised manuscript | Submitted version | Script | File |
|---|---|---|---|
| Fig. 1 | Fig. 1 | — | `figures/main/Fig1.png` |
| Fig. 2 | Fig. 2 | 01 | `figures/main/Fig2AB.*` |
| Fig. 3 | Fig. S3 (redrawn) | 12 | `figures/main/Fig3_SpatialTrajectory_local.*` |
| Fig. 4 | Fig. 3 | 03 | `figures/main/Fig3AB.*` |
| Fig. 5 | Fig. S4 (redrawn) | 12 | `figures/main/Fig5_SpatialTrajectory_global.*` |
| Fig. 6 | Fig. 4 | 04 | `figures/main/Fig4ABC.*` |
| Fig. S1, S2 | Fig. S1, S2 | 05–07 | `figures/supplementary/FigS1_*.png`, `FigS2_*.png` |
| Fig. S3 | Fig. S5 | 09 | `figures/supplementary/FigS5_EqualWeights.*` |
| Fig. S4 | new | 10, 11 | `figures/supplementary/revision_R1/FigS4_Case1_EngineWeights.*` |
| Fig. S5 | new | 10, 11 | `figures/supplementary/revision_R1/FigS5_RangeRestrictedThresholds.*` |
| Table S1 | new | 10, 14 | `results/revision_occupancy_classes.json` |
| Supplementary Animations S1, S2 | animated versions of Fig. S3, S4 | 08 | `figures/supplementary/FigS3_SpatialTrajectory_local.gif`, `FigS4_SpatialTrajectory_global.gif` |

### Earlier versions

An earlier version of the analysis (git history before October 2026) used the abundance-weighted LCBD as the uniqueness term and a local regression/IDW predictor at the local scale. Replacing LCBD by novelty raised the share of the Random→Oracle gap closed at n = 3,000 on GlobalFungi from 43% to 76% under otherwise identical settings; the comparison is reported in the manuscript.

---

## Requirements

R 4.5.2 (Windows 11, 16 threads, 32 GB RAM was used). Package versions used for the results in `results/`:

| Package | Version | | Package | Version |
|---|---|---|---|---|
| gstat | 2.1.5 | | ranger | 0.18.0 |
| automap | 1.1.20 | | Matrix | 1.7.4 |
| sp | 2.2.1 | | dplyr | 1.2.0 |
| sf | 1.0.24 | | data.table | 1.18.2.1 |
| foreach | 1.5.2 | | terra | 1.9.27 |
| doParallel | 1.0.17 | | ggplot2 | 4.0.2 |
| vegan | 2.7.2 | | patchwork | 1.3.2 |
| ggtern | 4.0.0 | | gridExtra | 2.3 |
| gganimate / gifski | 1.0.11 / 1.32.0.2 | | | |

Also needed when rebuilding the GlobalFungi subset from raw files: `geodata`.

The revision analyses (10–14) were run with the same R version and, in addition, `tidyr` 1.3.2, `jsonlite` 2.0.0, `rnaturalearth` 1.2.0 and `rnaturalearthdata` 1.0.0; `sf` and `ggplot2` had been updated to 1.1.3 and 4.0.4 by then.

```r
install.packages(c("gstat","automap","sp","sf","vegan","dplyr","foreach","doParallel",
                   "ranger","Matrix","data.table","terra","geodata","ggplot2",
                   "patchwork","ggtern","gridExtra","gganimate","gifski",
                   "tidyr","jsonlite","rnaturalearth","rnaturalearthdata"))
```

---

## Data

### Case 1 — local catchment (Shigyo et al. 2022) — included

| File | Description |
|---|---|
| `analysis/comm_data_Shigyo_et_al_2022.csv` | ASV table (rows = sites, columns = ASVs) |
| `analysis/site_data_Shigyo_et_al_2022.csv` | Site metadata (SiteID, lon, lat, pH, WC) |

### Case 2 — GlobalFungi v5 (Větrovský et al. 2020)

The raw GlobalFungi files (~12 GB) are **not** included. Download from https://globalfungi.com/:

| File needed | GlobalFungi filename |
|---|---|
| `GlobalFungi_5_sample_metadata.txt` | Sample metadata, GlobalFungi v5 |
| `GlobalFungi_5_SH_abundance_ITS1_ITS2.txt` | SH abundance table, GlobalFungi v5 |

The 5,000-sample subset was drawn (seed 123) from soil and topsoil samples with coordinates, measured pH and WorldClim values; it spans 341 studies, four sequencing platforms and ITS1/ITS2/both barcodes, and the SH table (ITS1 and ITS2 pooled, as released) was converted to presence/absence without rarefaction. The transformed objects derived from them (`comm_pa_GlobalFungi.rds`, `comm_pa_sp_GlobalFungi.rds`, `comm_hel_GlobalFungi.rds`, 12-column `master_data_GlobalFungi.rds`) are included under CC BY 4.0; see `DATA_LICENSE.md`.

`analysis/revision_manipulated_idx.rds` holds the row indices (in `master_data_GlobalFungi.rds`) of the 192 samples flagged `manipulated == "YES"` in the GlobalFungi sample metadata, matched by `sample_ID`. It is included so that 11 and 13 run without the complete metadata, which is not redistributed; 11 shows how the index is rebuilt when the metadata is available.

---

## Results

| File | Content |
|---|---|
| `results/simulation_results_Fig2AB.rds` | Cumulative richness per (simulation, n, strategy) for Case 1: BAS / BAS (equal weights) / Random / Oracle × 100 evaluation simulations (sims 51–150) × n = 5…30 |
| `results/simulation_results_Fig3AB.rds` | Cumulative richness per (simulation, n, strategy) for Case 2: BAS / BAS (equal weights) / Random / Oracle × 100 evaluation simulations (sims 11–110) × n = 1000…3000 |
| `results/gridsearch_results_local.rds` | Local weight grid search (66 combinations × 50 simulations) |
| `results/gridsearch_results_global.rds` | Global weight grid search (66 × 10) |
| `results/fig4_trajectories.rds` | Range-restricted taxa found and southern share per (simulation, n, strategy), both scales (Fig. 4 of the submitted version; Fig. 6 of the revised manuscript) |
| `results/revision_trajectories_local.rds`, `results/revision_trajectories_global.rds` | Order in which sites were selected in each evaluation run and strategy, and the predictive skill of the richness model (10) |
| `results/revision_summary.rds` | Taxa found per (simulation, n, strategy, occupancy threshold), predictive skill, share of manipulated-plot samples and of sites south of 20°N (11) |
| `results/revision_numbers.json` | Numbers quoted in the revised manuscript (13) |
| `results/revision_occupancy_classes.json` | Table S1: taxa found in non-overlapping occupancy classes and by read support (14) |

---

## Author

**Nobuhiko Shigyo** (corresponding author)
Graduate School of Horticulture, Chiba University, Japan — shigyo@chiba-u.jp

## Funding

Japan Science and Technology Agency (JST) ACT-X (Grant No. JPMJAX25L5).

## License

Code: MIT (see `LICENSE`). Data: CC BY 4.0 (see `DATA_LICENSE.md`).
