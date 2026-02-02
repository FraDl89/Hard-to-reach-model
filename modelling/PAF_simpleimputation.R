# Simple Monte-Carlo imputation-of-infector / PAF estimation
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(readr)
library(here)

# Adjust these if different
processed_path <- here::here("processed_data", "processed_data.rds")
param_names <- c("pi", "beta_age", "beta_N", "beta_F")
probs <- c(0.025, 0.5, 0.975)
if (!file.exists(processed_path)) stop("Processed data not found: ", processed_path)
processed_data <- readRDS(processed_path)
imputed_base <- processed_data$imputed_base
sensitivty_analysis_datasets <- processed_data$sensitivty_analysis_datasets
complete <- processed_data$complete

out_dir <- here::here("output", "simple_paf")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Core function: simulate PAF for a single dataset ----
# df: imputed dataset (rows = partners), must contain columns:
#   curr_id_ind (index identifier), finalhiv (partner HIV), finalhivindex (index HIV), sexworker (e.g. "Sexworkers"/"Non-sexworkers")
# n_sim: number of Monte Carlo repeats
# seed: optional RNG seed for reproducibility
# prob_ci: vector of quantile probabilities for output (defaults to 0.025,0.5,0.975)
simulate_PAF_dataset <- function(df, n_sim = 2000, seed = 2026, prob_ci = c(0.025, 0.5, 0.975)) {
  set.seed(seed)
  # keep only relevant partner records: index positive AND partner positive
  partners_pos <- df %>%
    filter(finalhivindex == "P", finalhiv == "P", sexind=="M") %>%
    # ensure group key is present
    filter(!is.na(curr_id_ind)) %>%
    select(curr_id_ind, sexworker)
  
  # group by index and create a list of partners per index
  partners_by_index <- partners_pos %>%
    group_by(curr_id_ind) %>%
    dplyr::summarise(partners = list(sexworker), .groups = "drop")
  
  # if no indices with positive partners -> return NA vector
  if (nrow(partners_by_index) == 0) {
    warning("No indexes with positive partners in dataset. Returning NA.")
    return(list(draws = rep(NA_real_, n_sim),
                summary = tibble::tibble(p_low = NA_real_, p_median = NA_real_, p_high = NA_real_)))
  }
  
  # Pre-extract the partner-lists for speed (list of character vectors)
  partner_lists <- partners_by_index$partners
  num_indices <- length(partner_lists)
  
  # Function to perform one iteration: sample one partner per index uniformly
  one_iter <- function() {
    # for each index, sample one element from partner_lists[[i]]
    sampled <- vapply(partner_lists, function(v) {
      # if length 0 (shouldn't happen), return NA
      if (length(v) == 0) return(NA_character_)
      # sample one uniformly
      v[sample.int(length(v), size = 1)]
    }, FUN.VALUE = character(1), USE.NAMES = FALSE)
    
    # Map sampled to logical: TRUE if FSW, robust to coding
    is_fsw <- sampled %in% c("Sexworkers", "sexworker", 1, "1", TRUE)
    
    # PAF estimate for this draw = fraction of sampled infectors who are FSW
    mean(is_fsw, na.rm = TRUE)
  }
  
  # run n_sim iterations
  draws <- vapply(seq_len(n_sim), function(i) one_iter(), FUN.VALUE = numeric(1))
  
  # summary quantiles
  q <- stats::quantile(draws, probs = prob_ci, na.rm = TRUE)
  summary_tbl <- tibble::tibble(p_low = q[1], p_median = q[2], p_high = q[3])
  
  list(draws = draws, summary = summary_tbl, n_indices = num_indices)
}

# ---- Wrapper: run on all datasets in a named list ----
# datasets_list: named list where each element is a dataset (data.frame)
# n_sim: number of repeats per dataset
run_simulation_on_list <- function(datasets_list, n_sim = 2000, seed = 2026, prob_ci = c(0.025,0.5,0.975)) {
  # seed base to allow reproducible but different streams per dataset
  base_seed <- seed
  res_list <- imap(datasets_list, function(df, nm) {
    message("Simulating dataset: ", nm)
    # use a different seed for each dataset to avoid identical draws
    s <- base_seed + abs(as.integer(sum(utf8ToInt(nm)))) %% 10000
    res <- simulate_PAF_dataset(df, n_sim = n_sim, seed = s, prob_ci = prob_ci)
    tibble::tibble(dataset = nm,
                   p_low = res$summary$p_low,
                   p_median = res$summary$p_median,
                   p_high = res$summary$p_high,
                   n_indices = res$n_indices,
                   draws = list(res$draws))
  })
  bind_rows(res_list)
}


# Run across list of sensitivity datasets (including baseline if you like)
all_datasets <- c(list(baseline = imputed_base), sensitivty_analysis_datasets)
res_all <- run_simulation_on_list(all_datasets, n_sim = 5000, seed = 2026)

# tidy table for publication
res_all_pub <- res_all %>%
  mutate(estimate = sprintf("%.3f (%.3f - %.3f)", p_median, p_low, p_high)) %>%
  select(dataset, n_indices, estimate, p_median, p_low, p_high)

readr::write_csv(res_all_pub, file.path(out_dir,"simple_simulation_PAF_summary.csv"))

# ---- Plot example: posterior (empirical) bands ----
# density overlay
dens_df <- bind_rows(lapply(seq_len(nrow(res_all)), function(i) {
  tibble::tibble(dataset = res_all$dataset[i], paf = res_all$draws[[i]])
}) ) %>% filter(!is.na(paf))

p1 <- ggplot(dens_df, aes(x = paf, fill = dataset, color = dataset)) +
  geom_density(alpha = 0.25) +
  labs(x = "PAF (fraction of sampled infectors who are FSW)", y = "Density") +
  theme_minimal()

ggsave(file.path(out_dir,"simple_simulation_PAF_density.png"), p1, width = 8, height = 4)

# ---- Optional: analytic approximation comment ----
# The Monte-Carlo above samples one partner per index uniformly; the PAF is the average of Bernoulli indicators
# (1 if sampled partner is FSW, 0 otherwise). For a fixed index i with k_i positive partners and f_i of them FSW,
# probability selected partner is FSW = f_i / k_i. The overall expected PAF (averaging over indices) equals mean_i (f_i/k_i).
# You can compute that directly (no MC) as:
analytic_paf <- function(df) {
  partners_pos <- df %>% filter(finalhivindex == "P", finalhiv == "P") %>%
    group_by(curr_id_ind) %>%
    dplyr::summarise(k = n(), f = sum(sexworker %in% c("Sexworkers","sexworker",1,"1",TRUE)), .groups = "drop") %>%
    mutate(p_i = ifelse(k==0, NA_real_, f / k))
  tibble::tibble(
    mean_p = mean(partners_pos$p_i, na.rm = TRUE),
    sd_p   = sd(partners_pos$p_i, na.rm = TRUE),
    n_index = nrow(partners_pos)
  )
}

# Save analytic paf for baseline
analytic_base <- analytic_paf(imputed_base)
readr::write_csv(tibble::tibble(method = "analytic", mean = analytic_base$mean_p, sd = analytic_base$sd_p, n_index = analytic_base$n_index),
                 file.path(out_dir,"simple_simulation_PAF_analytic_baseline.csv"))

# ---- End ----
