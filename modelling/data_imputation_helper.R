# data_imputation_helper.R
# Helper for imputing finalhiv, age_cat, sex_cat.
# Assumptions:
# - complete has columns: category, sexworker, finalhiv, finalhivindex, age_cat, sex_cat, enrollment_status (logical)
# - pt_tobe_imputed has same column names for targets (some values may be NA)
# - rows_to_impute: integer indices into pt_tobe_imputed
# - p_override: NULL or numeric in [0,1]; when provided, for targets with sexworker == "Sexworkers"
#   and finalhivindex == "P" set target finalhiv <- "P" with prob p_override (else "N").
#
# Returns list(imputed = out_df, donor_log = donor_log_df, summary = summary)

library(dplyr)

# ---- input validation ----
.validate_inputs <- function(complete, pt_tobe_imputed, rows_to_impute, id_col) {
  if (!is.data.frame(complete)) stop("complete must be a data.frame")
  if (!is.data.frame(pt_tobe_imputed)) stop("pt_tobe_imputed must be a data.frame")
  if (!is.numeric(rows_to_impute) && !is.integer(rows_to_impute)) stop("rows_to_impute must be numeric indices")
  if (length(rows_to_impute) == 0) stop("rows_to_impute is empty")
  if (!is.character(id_col) || length(id_col) != 1) stop("id_col must be a single column name string")
}

# ---- donor pool builder: only Partners/venue, enrolled TRUE, donors must have finalhiv/age_cat/sex_cat ----
build_donor_pool <- function(complete, id_col = "curr_id_ind") {
  required_core <- c("category", "sexworker", "finalhiv", "finalhivindex", "age_cat", "sex_cat", "enrollment_status")
  missing_core <- setdiff(required_core, names(complete))
  if (length(missing_core)) stop("complete is missing required cols: ", paste(missing_core, collapse = ", "))
  if (!is.logical(complete$enrollment_status)) stop("column 'enrollment_status' must be logical (TRUE/FALSE)")
  
  donors <- complete %>%
    filter(category %in% c("Partner", "venue"),
           enrollment_status == TRUE,
           !is.na(finalhiv),
           !is.na(age_cat),
           !is.na(sex_cat)) %>%
    dplyr::mutate(.donor_row = row_number())
  
  if (!id_col %in% names(donors)) donors[[id_col]] <- NA_character_
  donors
}

# ---- candidate selection: hard match on sexworker (+ finalhivindex optional), then prefer sex_cat, then age_cat ----
find_candidates <- function(donors,
                            sexworker_val,
                            finalhivindex_val = NULL,
                            desired_finalhiv = NULL,
                            sex_cat_val = NULL,
                            age_cat_val = NULL,
                            prefer_sexcat = TRUE,
                            prefer_age = TRUE) {
  cand <- donors %>% filter(sexworker == sexworker_val)
  if (!is.null(finalhivindex_val)) cand <- cand %>% filter(finalhivindex == finalhivindex_val)
  if (!is.null(desired_finalhiv)) cand <- cand %>% filter(finalhiv == desired_finalhiv)
  
  # prefer sex_cat first
  if (prefer_sexcat && !is.null(sex_cat_val)) {
    cand_sc <- cand %>% filter(sex_cat == sex_cat_val)
    if (nrow(cand_sc) > 0) cand <- cand_sc
  }
  # then prefer age
  if (prefer_age && !is.null(age_cat_val)) {
    cand_age <- cand %>% filter(age_cat == age_cat_val)
    if (nrow(cand_age) > 0) cand <- cand_age
  }
  cand
}

# ---- helper to sample & remove donors ----
.sample_one <- function(candidates) {
  if (nrow(candidates) == 0) return(NULL)
  candidates[sample(seq_len(nrow(candidates)), size = 1), , drop = FALSE]
}

.remove_donor <- function(donors, donor_row, id_col = "curr_id_ind") {
  if (is.null(donor_row)) return(donors)
  # remove by id_col if non-missing and present; otherwise by .donor_row
  if (!is.null(donor_row[[id_col]]) && !is.na(donor_row[[id_col]])) {
    val <- donor_row[[id_col]][1]
    donors %>% filter(.data[[id_col]] != val)
  } else {
    rem <- donor_row$.donor_row[1]
    donors %>% filter(.donor_row != rem)
  }
}

# ---- impute a single target row ----
# returns: list(imputed_finalhiv, imputed_age, imputed_sex_cat, donors, donor_used, note)
impute_one <- function(target_row, donors, p_override = NULL, no_replace = FALSE,
                       id_col = "curr_id_ind", prefer_sexcat = TRUE, prefer_age = TRUE) {
  sw_val <- target_row$sexworker[1]
  idx_status <- target_row$finalhivindex[1]
  target_age <- if ("age_cat" %in% names(target_row)) target_row$age_cat[1] else NULL
  target_sex_cat <- if ("sex_cat" %in% names(target_row)) target_row$sex_cat[1] else NULL
  
  # p_override: only for Sexworkers with index P -> set finalhiv by Bernoulli(p_override)
  if (!is.null(p_override) && identical(sw_val, "Sexworkers") && identical(idx_status, "P")) {
    imputed_finalhiv <- if (runif(1) < p_override) "P" else "N"
    # sex_cat for Sexworkers and venue recruits is 1 by rule
    imputed_sex_cat <- 1L
    
    # If age missing, optionally sample donor to get age only (do NOT use donor to set finalhiv)
    imputed_age <- NA_character_
    donor_used <- NULL
    if (is.null(target_age) || is.na(target_age)) {
      candidates_age <- find_candidates(donors,
                                        sexworker_val = sw_val,
                                        finalhivindex_val = idx_status,
                                        desired_finalhiv = NULL,
                                        sex_cat_val = NULL,
                                        age_cat_val = NULL,
                                        prefer_sexcat = prefer_sexcat,
                                        prefer_age = prefer_age)
      chosen_age <- .sample_one(candidates_age)
      if (!is.null(chosen_age)) {
        imputed_age <- chosen_age$age_cat[1]
        donor_used <- chosen_age
        if (no_replace) donors <- .remove_donor(donors, chosen_age, id_col = id_col)
      }
    } else {
      imputed_age <- target_age
    }
    
    return(list(imputed_finalhiv = imputed_finalhiv,
                imputed_age = imputed_age,
                imputed_sex_cat = imputed_sex_cat,
                donors = donors,
                donor_used = donor_used,
                note = "forced_p_override"))
  }
  
  # Baseline donor sampling: match sexworker + finalhivindex, prefer sex_cat then age_cat
  candidates <- find_candidates(donors,
                                sexworker_val = sw_val,
                                finalhivindex_val = idx_status,
                                desired_finalhiv = NULL,
                                sex_cat_val = target_sex_cat,
                                age_cat_val = target_age,
                                prefer_sexcat = prefer_sexcat,
                                prefer_age = prefer_age)
  if (nrow(candidates) == 0) {
    # fallback: relax finalhivindex
    candidates <- find_candidates(donors,
                                  sexworker_val = sw_val,
                                  finalhivindex_val = NULL,
                                  desired_finalhiv = NULL,
                                  sex_cat_val = target_sex_cat,
                                  age_cat_val = target_age,
                                  prefer_sexcat = prefer_sexcat,
                                  prefer_age = prefer_age)
  }
  
  chosen <- .sample_one(candidates)
  if (is.null(chosen) || nrow(chosen) == 0) {
    return(list(imputed_finalhiv = NA_character_,
                imputed_age = NA_character_,
                imputed_sex_cat = NA_integer_,
                donors = donors,
                donor_used = NULL,
                note = "no_donor_found"))
  }
  
  if (no_replace) donors <- .remove_donor(donors, chosen, id_col = id_col)
  
  list(imputed_finalhiv = chosen$finalhiv[1],
       imputed_age = chosen$age_cat[1],
       imputed_sex_cat = as.integer(chosen$sex_cat[1]),
       donors = donors,
       donor_used = chosen,
       note = "donor_sampled")
}

run_imputation <- function(complete, pt_tobe_imputed, rows_to_impute,
                           p_override = NULL, no_replace = FALSE,
                           id_col = "curr_id_ind", match_sexcat = TRUE,
                           match_age = TRUE, seed = NULL) {
  .validate_inputs(complete, pt_tobe_imputed, rows_to_impute, id_col)
  if (!is.null(seed)) set.seed(seed)
  
  donors <- build_donor_pool(complete, id_col = id_col)
  
  out_df <- pt_tobe_imputed
  donor_log <- vector("list", length(rows_to_impute))
  
  for (i in seq_along(rows_to_impute)) {
    r <- rows_to_impute[i]
    target_row <- out_df[r, , drop = FALSE]
    
    # record which fields are missing in the *original* target row
    need_finalhiv <- is.null(target_row$finalhiv) || is.na(target_row$finalhiv)
    need_age <- !("age_cat" %in% names(target_row)) || is.null(target_row$age_cat) || is.na(target_row$age_cat)
    need_sexcat <- !("sex_cat" %in% names(target_row)) || is.null(target_row$sex_cat) || is.na(target_row$sex_cat)
    
    if (!need_finalhiv && !need_age && !need_sexcat) {
      donor_log[[i]] <- tibble::tibble(imputed_row = r,
                                       donor_id = NA_character_,
                                       donor_row = NA_integer_,
                                       donor_finalhiv = out_df$finalhiv[r],
                                       donor_age = out_df$age_cat[r],
                                       donor_sex_cat = out_df$sex_cat[r],
                                       note = "already_present")
      next
    }
    
    res <- impute_one(target_row,
                      donors,
                      p_override = p_override,
                      no_replace = no_replace,
                      id_col = id_col,
                      prefer_sexcat = match_sexcat,
                      prefer_age = match_age)
    
    donors <- res$donors
    
    # fill only missing fields
    if (need_finalhiv && !is.null(res$imputed_finalhiv) && !is.na(res$imputed_finalhiv)) {
      out_df$finalhiv[r] <- res$imputed_finalhiv
    }
    if (need_age && !is.null(res$imputed_age) && !is.na(res$imputed_age)) {
      out_df$age_cat[r] <- res$imputed_age
    }
    if (need_sexcat) {
      # rule: if Sexworkers or venue recruits, sex_cat = 1 when missing
      if (identical(out_df$sexworker[r], "Sexworkers") || ("category" %in% names(out_df) && identical(out_df$category[r], "venue"))) {
        out_df$sex_cat[r] <- 1
      } else if (!is.null(res$imputed_sex_cat) && !is.na(res$imputed_sex_cat)) {
        out_df$sex_cat[r] <- res$imputed_sex_cat
      }
    }
    
    donor_id_val <- if (!is.null(res$donor_used) && id_col %in% names(res$donor_used)) as.character(res$donor_used[[id_col]][1]) else NA_character_
    donor_row_val <- if (!is.null(res$donor_used)) res$donor_used$.donor_row[1] else NA_integer_
    donor_finalhiv_val <- if (!is.null(res$donor_used)) res$donor_used$finalhiv[1] else NA_character_
    donor_age_val <- if (!is.null(res$donor_used)) res$donor_used$age_cat[1] else NA_character_
    donor_sexcat_val <- if (!is.null(res$donor_used)) as.integer(res$donor_used$sex_cat[1]) else NA_integer_
    
    donor_log[[i]] <- tibble::tibble(imputed_row = r,
                                     donor_id = donor_id_val,
                                     donor_row = donor_row_val,
                                     donor_finalhiv = donor_finalhiv_val,
                                     donor_age = donor_age_val,
                                     donor_sex_cat = donor_sexcat_val,
                                     note = res$note)
  }
  
  donor_log_df <- dplyr::bind_rows(donor_log)
  summary <- list(
    n_requested = length(rows_to_impute),
    n_imputed = sum(donor_log_df$note %in% c("donor_sampled", "forced_p_override"), na.rm = TRUE),
    n_no_donor = sum(donor_log_df$note == "no_donor_found", na.rm = TRUE)
  )
  
  list(imputed = out_df, donor_log = donor_log_df, summary = summary)
}

# ---- convenience: compute prevalence among originally-missing FSWs with index P
compute_imputed_prevalence <- function(imputed_result, pt_original_missing_mask, sexworker_label = "Sexworkers") {
  imputed_df <- imputed_result$imputed
  if (length(pt_original_missing_mask) != nrow(imputed_df)) stop("mask length mismatch")
  mask <- pt_original_missing_mask & (imputed_df$sexworker == sexworker_label) & (imputed_df$finalhivindex == "P")
  if (sum(mask, na.rm = TRUE) == 0) return(NA_real_)
  mean(imputed_df$finalhiv[mask] == "P", na.rm = TRUE)
}
