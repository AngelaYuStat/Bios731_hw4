# BIOS 731 — Homework 4: Bayesian Inference for Mixture Models

## Project structure

```
bios731_hw4/
├── R/
│   ├── gibbs_mixture.R      # Gibbs sampler
│   ├── cavi_mixture.R       # ELBO + CAVI
│   └── sim_functions.R      # single-replicate simulation runner
├── scripts/
│   ├── run_sim.R            # cluster batch script (reads SLURM_ARRAY_TASK_ID + n)
│   ├── submit_n100.sh       # SLURM array job for n = 100  (500 reps)
│   ├── submit_n1000.sh      # SLURM array job for n = 1000 (500 reps)
│   └── submit_n10000.sh     # SLURM array job for n = 10000 (500 reps)
├── analysis/
│   ├── aggregate_results.R  # collects results/, produces bias/coverage plots
│   ├── bias_plot.png
│   └── coverage_plot.png
├── results/
│   ├── n_100/               # rep_0001.rds … rep_0500.rds
│   ├── n_1000/
│   └── n_10000/
├── bios731_hw4.Rproj
└── HW4.Rmd
```

## How to run

### 1. Open the project in RStudio

Double-click `bios731_hw4.Rproj`. This sets the working directory to the project root, which is required for all `source("R/...")` paths to resolve correctly.

### 2. Knit the report

Open `HW4.Rmd` and click **Knit**, or run from the console:

```r
rmarkdown::render("HW4.Rmd")
```

This loads all functions from `R/`, fits Gibbs and CAVI on the Old Faithful data, includes the simulation plots from `analysis/`, and produces the PDF.

### 3. Use functions interactively

```r
source("R/gibbs_mixture.R")
source("R/cavi_mixture.R")

data("faithful")
fit <- gibbs_mixture(faithful$waiting, K = 2, sigma2 = 100)
fit$mu_mean
```

### 4. Run the full simulation on the cluster (SLURM)

From the project root on the cluster, submit one job array per sample size:

```bash
sbatch scripts/submit_n100.sh
sbatch scripts/submit_n1000.sh
sbatch scripts/submit_n10000.sh
```

Each script submits 500 array jobs (one per replicate). Each job runs `scripts/run_sim.R` and saves one `.rds` file to `results/n_<n>/rep_XXXX.rds`.

### 5. Aggregate results after all jobs complete

```r
source("analysis/aggregate_results.R")
```

Reads all per-replicate `.rds` files, combines them into `results/all_results.rds`, and saves bias and coverage plots to `analysis/`.

## Dependencies

```r
install.packages(c("tidyverse", "coda", "patchwork"))
```
