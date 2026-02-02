# ========== START: unified Stan-run + baseline + sensitivity block ==========
library(dplyr)
library(tidyr)
library(readr)
library(rstan)
library(ggplot2)
library(bayesplot)
library(purrr)
library(here)


here::i_am("modelling/h2r_network.R")

# Adjust these if different
processed_path <- here::here("processed_data", "processed_data.rds")
param_names <- c("pi", "beta_age", "beta_N", "beta_F")
probs <- c(0.025, 0.5, 0.975)
if (!file.exists(processed_path)) stop("Processed data not found: ", processed_path)
processed_data <- readRDS(processed_path)
imputed_base <- processed_data$imputed_base
sensitivty_analysis_datasets <- processed_data$sensitivty_analysis_datasets
complete <- processed_data$complete

stan_file <- here::here("modelling", "stan_model_adjusted.stan") 
out_dir <- here::here("output", "stan_runs")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Sampling settings 
SAM_ITER   <- 10000
SAM_WARMUP <- 2500
SAM_CHAINS <- 4
SAM_SEED   <- 12345
SAM_CONTROL <- list(adapt_delta = 0.98, max_treedepth = 15)

BETA_F_COL <- 4
PARAM_NAMES <- c("pi", "beta_age", "beta_N", "beta_F")

# Ensure rstan caches compiled models and uses cores
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

# --- Compile Stan model ONCE ---
model_compiled <- rstan::stan_model(stan_file)
message("Stan model compiled.")

# --- Helper: build the Stan data list expected by the Stan program ---
# The matrices must have columns in the same order as gamma in Stan:
#   col1 = intercept (1)
#   col2 = age (numeric or categorical index)
#   col3 = many partners (0/1)
#   col4 = fsw (0/1)

run_stan_model <- function(complete, pt_imputed, model_compiled,
                           iter = SAM_ITER, warmup = SAM_WARMUP, chains = SAM_CHAINS, seed = SAM_SEED,
                           control = list(adapt_delta = 0.98, max_treedepth = 15)) {
  
  # --- prepare pt_imputed variables exactly as in your intended code ---
  pt_imputed <- pt_imputed %>%
    dplyr::mutate(
      # map id -> numeric using complete's study ids
      # caller must ensure complete$study_id_ind contains all ids used in pt_imputed
      age_band = as.integer(!(age_cat %in% c("<18", "18-24"))),
      many_partners = sex_cat,
      femalesexworker = !(sexworker == "Non-sexworkers")
    )
  
  # numeric id mapping from complete 
  master_ids <- sort(unique(complete$study_id_ind))
  id_map <- setNames(seq_along(master_ids), master_ids)
  complete$numid <- as.numeric(id_map[as.character(complete$study_id_ind)])
  pt_imputed$numid <- as.numeric(id_map[as.character(pt_imputed$study_id_ind)])
  
  # helper: subset and return matrix 
  subset_by_stat <- function(data, finalhivindex_val, sex_val = "M", finalhiv_val,
                             select_vars = c("numid", "age_band", "many_partners", "femalesexworker"),
                             arrange_by = "numid", drop_na_vars = NULL) {
    if (is.null(drop_na_vars)) drop_na_vars <- select_vars
    
    data %>%
      dplyr::filter(.data$finalhivindex == finalhivindex_val,
                    .data$sex == sex_val,
                    .data$finalhiv == finalhiv_val) %>%
      dplyr::arrange(.data[[arrange_by]]) %>%
      dplyr::select(dplyr::all_of(select_vars)) %>%
      tidyr::drop_na(dplyr::all_of(drop_na_vars)) %>%
      data.matrix()
  }
  
  # build matrices exactly as in your earlier code (m/f refers to the partner not the index)
  neg_partners_neg_ind_m <- subset_by_stat(pt_imputed, "N", "M", "N", c("age_band","many_partners","femalesexworker"))
  neg_partners_pos_ind_m <- subset_by_stat(pt_imputed, "P", "M", "N", c("age_band","many_partners","femalesexworker"))
  pos_partners_neg_individual_m <- subset_by_stat(pt_imputed, "N", "M", "P", c("age_band","many_partners","femalesexworker"))
  pos_partners_pos_individual_m <- subset_by_stat(pt_imputed, "P", "M", "P", c("age_band","many_partners","femalesexworker"))
  
  neg_partners_neg_ind_f <- subset_by_stat(pt_imputed, "N", "F", "N", c("age_band","many_partners","femalesexworker"))
  neg_partners_pos_ind_f <- subset_by_stat(pt_imputed, "P", "F", "N", c("age_band","many_partners","femalesexworker"))
  pos_partners_neg_individual_f <- subset_by_stat(pt_imputed, "N", "F", "P", c("age_band","many_partners","femalesexworker"))
  pos_partners_pos_individual_f <- subset_by_stat(pt_imputed, "P", "F", "P", c("age_band","many_partners","femalesexworker"))
  
  # add intercept column (pi_cat = 1)
  add_intercept <- function(mat) {
    if (nrow(mat) == 0) return(matrix(0.0, nrow = 0, ncol = ncol(mat) + 1))
    cbind(pi_cat = 1, mat)
  }
  
  neg_partners_neg_ind_m <- add_intercept(neg_partners_neg_ind_m)
  neg_partners_pos_ind_m <- add_intercept(neg_partners_pos_ind_m)
  pos_partners_neg_individual_m <- add_intercept(pos_partners_neg_individual_m)
  pos_partners_pos_individual_m <- add_intercept(pos_partners_pos_individual_m)
  
  neg_partners_neg_ind_f <- add_intercept(neg_partners_neg_ind_f)
  neg_partners_pos_ind_f <- add_intercept(neg_partners_pos_ind_f)
  pos_partners_neg_individual_f <- add_intercept(pos_partners_neg_individual_f)
  pos_partners_pos_individual_f <- add_intercept(pos_partners_pos_individual_f)
  
  # sanity checks (same as you wanted)
  stopifnot(is.matrix(neg_partners_neg_ind_f), is.numeric(neg_partners_neg_ind_f))
  stopifnot(is.matrix(neg_partners_pos_ind_f), is.numeric(neg_partners_pos_ind_f))
  stopifnot(is.matrix(pos_partners_neg_individual_f), is.numeric(pos_partners_neg_individual_f))
  stopifnot(is.matrix(pos_partners_pos_individual_f), is.numeric(pos_partners_pos_individual_f))
  
  cats <- ncol(neg_partners_neg_ind_f)
  stopifnot(cats == ncol(neg_partners_pos_ind_f),
            cats == ncol(pos_partners_neg_individual_f),
            cats == ncol(pos_partners_pos_individual_f))
  
  any_na <- function(m) any(is.na(m))
  stopifnot(!any_na(neg_partners_neg_ind_f),
            !any_na(neg_partners_pos_ind_f),
            !any_na(pos_partners_neg_individual_f),
            !any_na(pos_partners_pos_individual_f))
  
  stopifnot(nrow(neg_partners_neg_ind_f) >= 0,
            nrow(neg_partners_pos_ind_f) >= 0,
            nrow(pos_partners_neg_individual_f) >= 0,
            nrow(pos_partners_pos_individual_f) >= 0)
  
  # Build the list for stan (use the female matrices as you used previously for checks)
  list_partners_indexes <- list(
    categories = cats,
    num_neg_neg_ind_row = nrow(neg_partners_neg_ind_f),
    num_neg_pos_ind_row = nrow(neg_partners_pos_ind_f),
    num_pos_neg_row = nrow(pos_partners_neg_individual_f),
    num_pos_pos_row = nrow(pos_partners_pos_individual_f),
    neg_partners_neg_ind = neg_partners_neg_ind_f,
    neg_partners_pos_ind = neg_partners_pos_ind_f,
    pos_partners_neg_indices = pos_partners_neg_individual_f,
    pos_partners_pos_indices = pos_partners_pos_individual_f
  )
  
  # single sampling call; assign extracted and return it
  fit <- rstan::sampling(
    model_compiled,
    data = list_partners_indexes,
    iter = iter,
    warmup = warmup,
    chains = chains,
    seed = seed,
    control = control
  )
  
  extracted <- rstan::extract(fit, permuted = FALSE)  # optional: keep chains, but permuted=FALSE gives array [iter, chain, params]
  extracted_perm <- rstan::extract(fit)                # usual permuted draws for easy summaries
  list(fit = fit, extracted = extracted_perm, draws_array = rstan::extract(fit, permuted = FALSE))
  
}



# --- helper: summarise factor draws into publishable table ---
summarise_factor <- function(extracted, param_names, probs = probs) {
  stopifnot("factor" %in% names(extracted))
  qf <- apply(extracted$factor, 2, quantile, probs = probs, na.rm = TRUE)
  tibble::tibble(
    parameter = param_names,
    q05 = qf[1,],
    q50 = qf[2,],
    q95 = qf[3,]
  ) %>% mutate(across(starts_with("q"), ~ round(.x, 3)),
               estimate = sprintf("%.3f (%.3f - %.3f)", q50, q05, q95))
}

# --- helper: calculate PAF draws and summary given extracted$factor and dataset ---
compute_PAF_from_extracted <- function(extracted, data, param_names, probs = probs) {
  betaF_draws <- as.numeric(extracted$factor[, which(param_names == "beta_F")])
  dat_sub <- data %>% filter(finalhiv == "P", finalhivindex == "P", sexind=="M")
  dat_sub <- dat_sub %>% mutate(fsw = (sexworker != "Non-sexworkers"))

  paf_vector<- sapply(betaF_draws[1:1000], calc <- function(beta){
    pr<-dat_sub %>% dplyr::group_by(curr_id_ind) %>% 
      dplyr::summarise(p_fsw = beta* sum(fsw==1)/ (beta* sum(fsw==1) + sum(fsw==0)))
    mean(pr$p_fsw)
  })
  q <- quantile(paf_vector, probs = probs, na.rm = TRUE)
  list(draws=paf_vector,summary = tibble::tibble(component = "PAF_betaF",
                                p05 = q[1], p50 = q[2], p95 = q[3],
                                estimate = sprintf("%.3f (%.3f - %.3f)", q[2], q[1], q[3])))
}

# --- 1) Baseline run (single dataset) ---
message("Running baseline...")
baseline_res <- run_stan_model(complete, imputed_base,model_compiled)   # returns list(fit, extracted)

# sanity
if (!("fit" %in% names(baseline_res) && "extracted" %in% names(baseline_res))) {
  stop("run_stan_model must return list(fit, extracted). See instructions.")
}
# parameter summary (factor)
df_baseline_params <- summarise_factor(baseline_res$extracted, param_names, probs)
readr::write_csv(df_baseline_params, file.path(out_dir, "baseline_parameters.csv"))

# PAF baseline
paf_baseline <- compute_PAF_from_extracted(baseline_res$extracted, imputed_base, param_names, probs)
readr::write_csv(paf_baseline$summary, file.path(out_dir, "PAF_baseline.csv"))

# save full baseline object
saveRDS(list(fit = baseline_res$fit, extracted = baseline_res$extracted,
             params = df_baseline_params, paf = paf_baseline),
        file = file.path(out_dir, "stan_run_baseline.rds"))

# --- 2) Sensitivity analysis: apply same function over list of datasets ---
message("Running sensitivity across datasets...")
results_list <- lapply(names(sensitivty_analysis_datasets), function(nm) {
  message("Dataset: ", nm)
  dat <- sensitivty_analysis_datasets[[nm]]
  
  # run model (assumes run_stan_model returns list(fit, extracted))
  res <- run_stan_model(complete, dat, model_compiled)
  fit <- res$fit
  extracted <- res$extracted
  
  # parameter summary (factor)
  df_params <- summarise_factor(extracted, param_names, probs) %>% mutate(dataset = nm)
  
  # optionally log-scale gamma summary (if exists)
  df_gamma <- if ("gamma" %in% names(extracted)) {
    qg <- apply(extracted$gamma, 2, quantile, probs = probs, na.rm = TRUE)
    tibble::tibble(parameter = paste0("log_", param_names),
                   q05 = qg[1,], q50 = qg[2,], q95 = qg[3,]) %>%
      mutate(across(starts_with("q"), ~ round(.x, 3)),
             estimate = sprintf("%.3f (%.3f - %.3f)", q50, q05, q95)) %>%
      mutate(dataset = nm)
  } else tibble::tibble()
  
  # PAF
  paf_res <- compute_PAF_from_extracted(extracted, dat, param_names, probs)
  paf_summary <- paf_res$summary %>% mutate(dataset = nm)
  
  # diagnostics from fit
  sumtab <- rstan::summary(fit)$summary
  # pick rows for gamma[i] and factor[i] (if present) and scalar parameters
  pick <- grep("^(gamma|factor)\\[|^pi$|^beta", rownames(sumtab), value = TRUE)
  diag_df <- if (length(pick)>0) {
    as.data.frame(sumtab[pick, c("mean","sd","n_eff","Rhat")])
  } else {
    data.frame()
  }
  if (nrow(diag_df)>0) diag_df$param <- rownames(sumtab)[pick]
  
  # save everything to disk for later plotting / inspection
  saveRDS(list(fit = fit, extracted = extracted,
               params = df_params, gamma = df_gamma, paf = paf_summary, diagnostics = diag_df),
          file = file.path(out_dir, paste0("stan_run_", nm, ".rds")))
  
  # return a compact summary for table-building
  list(dataset = nm, params = df_params, gamma = df_gamma, paf = paf_summary, diag = diag_df, paf_draws = paf_res$draws, fit = fit, extracted = extracted)
})

# Build tidy tables
df_params_all <- bind_rows(lapply(results_list, function(x) x$params))
df_gamma_all  <- bind_rows(lapply(results_list, function(x) x$gamma))
df_paf_all    <- bind_rows(lapply(results_list, function(x) x$paf))
df_diag_all   <- do.call(rbind, lapply(results_list, function(x) if(nrow(x$diag)>0) x$diag else NULL))

# add baseline to sensitivity tables if you want a single file
df_params_all <- bind_rows(df_baseline_params %>% mutate(dataset = "baseline"), df_params_all)
df_paf_all <- bind_rows(paf_baseline$summary %>% mutate(dataset = "baseline"), df_paf_all)

readr::write_csv(df_params_all, file.path(out_dir, "sensitivity_parameter_factors.csv"))
if (nrow(df_gamma_all)>0) readr::write_csv(df_gamma_all, file.path(out_dir, "sensitivity_parameter_gamma.csv"))
readr::write_csv(df_paf_all, file.path(out_dir, "sensitivity_PAF_summary.csv"))
if (nrow(df_diag_all)>0) readr::write_csv(df_diag_all, file.path(out_dir, "sensitivity_sampler_diagnostics.csv"))


# ===============================
# Collect posterior PAF draws
# ===============================

# baseline PAF draws (already implied by beta_F posterior)
baseline_paf_draws <- compute_PAF_from_extracted(
  baseline_res$extracted,
  imputed_base,
  param_names,
  probs
)$draws

baseline_df <- tibble(
  dataset = "baseline",
  paf = baseline_paf_draws
)

# sensitivity PAF draws (already stored in results_list)
sensitivity_df <- bind_rows(lapply(results_list, function(x) {
  tibble(
    dataset = x$dataset,
    paf = x$paf_draws
  )
}))

paf_draws_df <- bind_rows(baseline_df, sensitivity_df) %>%
  filter(!is.na(paf))

p_paf_density <- ggplot(paf_draws_df, aes(x = paf, colour = dataset, fill = dataset)) +
  geom_density(alpha = 0.25, linewidth = 0.4) +
  theme_minimal() +
  labs(
    x = "PAF",
    y = "Density",
    title = "Posterior distribution of PAF (induced by beta_F posterior)"
  )

ggsave(
  file.path(out_dir, "PAF_posterior_density.png"),
  p_paf_density,
  width = 8,
  height = 4,
  dpi = 300
)