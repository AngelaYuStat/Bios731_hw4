args   <- commandArgs(trailingOnly = TRUE)
rep_id <- as.integer(args[1])
n      <- as.integer(args[2])

library(here)
here::i_am("scripts/run_sim.R")
set.seed(rep_id + n)  

source(here::here("R/gibbs_mixture.R"))
source(here::here("R/cavi_mixture.R"))
source(here::here("R/sim_functions.R"))

result        <- run_one_sim(n = n)
result$rep_id <- rep_id
result$n      <- n

out_dir <- here::here("results", paste0("n_", n))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(result, file.path(out_dir, sprintf("rep_%04d.rds", rep_id)))
cat("Saved: n =", n, "rep =", rep_id, "\n")