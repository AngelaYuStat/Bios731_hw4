library(tidyverse)
library(here)
here::i_am("analysis/aggregate_results.R")

# ── Aggregate all per-job RDS files ──────────────────────────────────────────
rds_files <- list.files(here::here("results"), pattern = "\\.rds$", 
                        full.names = TRUE, recursive = TRUE)
all_res   <- bind_rows(lapply(rds_files, readRDS))
saveRDS(all_res, here::here("results/all_results.rds"))

# ── Bias summary ──────────────────────────────────────────────────────────────
bias_summary <- all_res %>%
  pivot_longer(
    cols      = c(gibbs_bias, cavi_bias),
    names_to  = "method",
    values_to = "bias"
  ) %>%
  mutate(
    method    = recode(method, gibbs_bias = "Gibbs", cavi_bias = "CAVI"),
    component = factor(paste0("mu[", component, "]=", mu_true))
  ) %>%
  group_by(n, method, component, mu_true) %>%
  summarise(
    mean_bias = mean(bias),
    mc_se     = sd(bias) / sqrt(n()),
    .groups   = "drop"
  )

p_bias <- ggplot(bias_summary,
                 aes(x = factor(n), y = mean_bias, colour = method, group = method)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = mean_bias - 1.96 * mc_se,
                    ymax = mean_bias + 1.96 * mc_se),
                width = 0.15, position = position_dodge(0.3)) +
  geom_point(size = 2.5, position = position_dodge(0.3)) +
  facet_wrap(~component, scales = "free_y", labeller = label_parsed) +
  labs(title = "Bias of mu estimates by method and sample size",
       x = "n", y = "Bias", colour = "Method") +
  theme_bw() +
  theme(legend.position = "bottom")
p_bias
# ── Coverage summary ──────────────────────────────────────────────────────────
cov_summary <- all_res %>%
  pivot_longer(
    cols      = c(gibbs_cover, cavi_cover),
    names_to  = "method",
    values_to = "cover"
  ) %>%
  mutate(
    method    = recode(method, gibbs_cover = "Gibbs", cavi_cover = "CAVI"),
    component = factor(paste0("mu[", component, "]=", mu_true))
  ) %>%
  group_by(n, method, component) %>%
  summarise(
    coverage = mean(cover),
    mc_se    = sqrt(coverage * (1 - coverage) / n()),
    .groups  = "drop"
  )

p_cov <- ggplot(cov_summary,
                aes(x = factor(n), y = coverage, colour = method, group = method)) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(ymin = coverage - 1.96 * mc_se,
                    ymax = coverage + 1.96 * mc_se),
                width = 0.15, position = position_dodge(0.3)) +
  geom_point(size = 2.5, position = position_dodge(0.3)) +
  facet_wrap(~component, labeller = label_parsed) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(title = "Coverage of 95% intervals by method and sample size",
       x = "n", y = "Coverage", colour = "Method") +
  theme_bw() +
  theme(legend.position = "bottom")
p_cov
ggsave(here::here("analysis/bias_plot.png"),     p_bias, width = 10, height = 6)
ggsave(here::here("analysis/coverage_plot.png"), p_cov,  width = 10, height = 6)
