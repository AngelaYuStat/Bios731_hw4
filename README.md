# BIOS 731 — Homework 4: Bayesian Inference for Mixture Models

## Project structure

```
bios731_hw4/
├── R/
│   ├── gibbs_mixture.R      # Gibbs sampler
│   ├── cavi_mixture.R       # ELBO + CAVI
│   └── sim_functions.R      # single-replicate simulation runner
├── scripts/
│   ├── run_sim.R            # cluster batch script (reads SLURM_ARRAY_TASK_ID)
│   └── submit_sim.sh        # SLURM array submission
├── analysis/
│   └── aggregate_results.R  # collects results/, produces bias/coverage plots
├── bios731_hw4.Rproj
└── HW4_solution.Rmd
```

## How to run

### 1. Open the project in RStudio

Double-click `bios731_hw4.Rproj`. This sets the working directory to the project root, which is required for all `source("R/...")` paths to resolve correctly.

### 2. Knit the report

Open `HW4_solution.Rmd` and click **Knit**, or run from the console:

```r
rmarkdown::render("HW4_solution.Rmd")
```

This loads all functions from `R/`, fits Gibbs and CAVI on the Old Faithful data, runs a small local simulation (50 reps), and produces the PDF.

### 3. Use functions interactively

```r
source("R/gibbs_mixture.R")
source("R/cavi_mixture.R")

data("faithful")
fit <- gibbs_mixture(faithful$waiting, K = 2, sigma2 = 100)
fit$mu_mean
```

### 4. Run the full simulation on the cluster (SLURM)

From the project root on the cluster:

```bash
sbatch scripts/submit_sim.sh
```

This submits 1500 array jobs (500 replicates × 3 sample sizes: n = 100, 1000, 10000). Each job saves one `.rds` file to `results/`.

### 5. Aggregate results after all jobs complete

```r
source("analysis/aggregate_results.R")
```

Reads all `results/*.rds`, combines them into `results/all_results.rds`, and saves bias and coverage plots to `analysis/`.

## Dependencies

```r
install.packages(c("tidyverse", "coda", "patchwork"))
```
