library(ggpubr)
library(rstan)
library(here)
library(ggplot2)
library(igraph)
library(tidyverse)
library(ggthemes)
library(gridExtra)
library(plyr) #this replaces here!!
library(dplyr)
library(socialmixr)
library(gridExtra)
library(digest)
library(officer)
library(flextable)

here::i_am("modelling/h2r_network.R")
options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)


set.seed(8052025) # just to make it reproducible
#age buckets for sampling purposes
get_age_grp <- function(dataset, ageyrs) {
  cut(
    dataset[[ageyrs]],
    breaks = c(12, 18, 25, 30, 35, 40, 45, 76, 90),
    labels = c("<18", "18-24", "25-29", "30-34", "35-39", "40-44", "45+", NA),
    right = FALSE
  )
}

load(file.path(here::here(),"data","ind_fixed.RData"))
ind$age_cat = get_age_grp(ind, "ageyrs")
ind <- ind %>% mutate(sexp1yr=if_else(sexp1yr<94, sexp1yr, NA))
ind <- ind %>% mutate(sex_cat = if_else(is.na(sexp1yr), NA, !(sexp1yr %in% c(0,1,2)) ) )

table(ind$finalhiv)
#partners of cases
load(here::here("data", "pt_fixed.RData"))
pt$age_cat =  get_age_grp(pt, "ageyrs")
#add missing columns for compatibility
pt$religion1 = NA
pt$partner_cat = NA

pt <- pt %>% mutate(sexp1yr=if_else(sexp1yr<94, sexp1yr, NA))
pt <- pt %>% mutate(sex_cat = if_else(is.na(sexp1yr), NA, !(sexp1yr %in% c(0,1,2)) ) )

#case
table(pt$finalhiv)

#venues (fsw enrolled here)
load(file.path(here::here(), "data","vn_fixed.RData"))
vn$age_cat =  get_age_grp(vn, "ageyrs")
vn$religion1 = NA
vn$partner_cat = NA
vn$category = "venue"
vn$sex_cat = 1 #assume all people recurited at venues are FSWs with many partners
table(vn$finalhiv)
#full data

complete <- rbind(ind, pt,vn)


vn = vn %>%left_join(., 
                     ind %>% dplyr::select(study_id_ind,age_cat, sex, sex_cat, finalhiv) %>% dplyr::rename(age_cat_index=age_cat,
                                                                                             sexind = sex,
                                                                                             finalhivindex=finalhiv,
                                                                                             sex_cat_index = sex_cat),
                     by="study_id_ind")
pt = pt %>%left_join(., 
                     ind %>% dplyr::select(study_id_ind,age_cat,sex, sex_cat, finalhiv) %>% dplyr::rename(age_cat_index=age_cat,
                                                                                                          sexind = sex,
                                                                                             finalhivindex=finalhiv,
                                                                                             sex_cat_index = sex_cat),
                     by="study_id_ind")
complete = complete %>%left_join(., 
                                 ind %>% dplyr::select(study_id_ind,age_cat,sex,sex_cat, finalhiv) %>% 
                                   dplyr::rename(age_cat_index=age_cat,finalhivindex=finalhiv,
                                                 sexind = sex,
                                                 sex_cat_index = sex_cat),
                                 by="study_id_ind")


##############################################################################
# PART 1: DATA IMPUTATION:
# As per Griffin + Kate email 02/05/2025:
# We think that the best solution is to conduct some sensitivity analyses where 
# we vary the HIV prevalence of missing FSW partners of cases. 
# Perhaps 35.3% (prevalence of HIV in venue-enrolled FSW), 50%, 
# and 64.7% (prevalence of HIV in FSW partners of cases). 
# I think for your method you are imputing by choosing partners randomly, 
# so maybe separate the partners into HIV positive and HIV negative groups 
# and randomly choose a group (at the specified HIV proportion) to select randomly from.
#look at transactional sex
##############################################################################

#prevalences
prev_pt <- nrow(pt %>% filter(!is.na(finalhiv)) %>% filter(finalhiv=="P"))/nrow(pt %>% filter(!is.na(finalhiv)))
prev_case_pt <- nrow(pt %>% filter(!is.na(finalhiv), finalhivindex=="P") %>% filter(finalhiv=="P"))/nrow(pt %>% filter(!is.na(finalhiv), finalhivindex=="P")) 

prev_vn <- nrow(vn %>% filter(!is.na(finalhiv)) %>% filter(finalhiv=="P"))/nrow(vn %>% filter(!is.na(finalhiv)))
prev_case_vn <- nrow(vn %>% filter(!is.na(finalhiv)) %>% filter(finalhiv=="P"))/nrow(vn %>% filter(!is.na(finalhiv)))

#Prevalence among FSW partners of cases
complete %>% filter(finalhivindex=="P", category=="Partner", sexworker=="Sexworkers") -> pt_of_pos
prev_fsw_pt =  nrow(pt_of_pos %>% filter(!is.na(finalhiv)) %>% filter(finalhiv=="P"))/nrow(pt_of_pos %>% filter(!is.na(finalhiv)))

#Confidence interval on FSW partners of positve
library(stats)
CI_prev = prop.test(nrow(pt_of_pos %>% filter(!is.na(finalhiv)) %>% filter(finalhiv=="P")),
          nrow(pt_of_pos %>% filter(!is.na(finalhiv))), conf.level=0.80, correct = TRUE)
lower_CI_prev = CI_prev$conf.int[[1]]
upper_CI_prev = CI_prev$conf.int[[2]]

#Select only enrolled partners for data imputation
pt <- pt %>% dplyr::mutate(enrollment_status=if_else(enrolled_label=="Enrolled", T, F ))
vn <- vn %>% dplyr::mutate(enrollment_status=if_else(enrolled_label=="Enrolled", T, F ))
complete <- complete%>% dplyr::mutate(enrollment_status=if_else(enrolled_label=="Enrolled", T, F ))


#covariates of interest: 
pt_tobe_imputed = pt %>% dplyr::select(study_id_ind, curr_id_ind, enrollment_status, sexind, sex, age_cat, age_cat_index,
                                       sex_cat,
                                finalhiv,finalhivindex, sexp1yr, sexworker) 

complete_used = complete %>% dplyr::select(study_id_ind, curr_id_ind, category, sexind, enrollment_status, age_cat, age_cat_index,
                        finalhiv,sex_cat,finalhivindex, sex,occupation,sexp1yr, 
                        sexworker) %>% drop_na()
pos = pt_tobe_imputed %>% filter(finalhivindex=="P")

#rows in the partners datasets that need to be filled
rows_to_impute <- which((pt_tobe_imputed$enrollment_status == FALSE  | 
                           is.na(pt_tobe_imputed$finalhiv) | is.na(pt_tobe_imputed$sex_cat) ))
shuffled_rows = sample(rows_to_impute, size=length(rows_to_impute))


source("data_imputation_helper.R")

# covariates in descending priority 
covs <- c("sex","age_cat")   # age + sex matching 
pt_mask_missing_finalhiv <- is.na(pt_tobe_imputed$finalhiv)
pt_mask_missing_fsw_pos <- pt_mask_missing_finalhiv & (pt_tobe_imputed$sexworker == "Sexworkers") & (pt_tobe_imputed$finalhivindex == "P")

# diagnostic: which rows yield empty candidate pool after full relaxation
res_base <- run_imputation(complete = complete_used,
                           pt_tobe_imputed = pt_tobe_imputed, 
                           rows_to_impute = shuffled_rows, 
                           p_override = NULL, seed = 2026)
table(res_base$donor_log$note)
compute_imputed_prevalence(res_base, pt_mask_missing_fsw_pos)
imputed_base <- res_base$imputed

# Check prevalence
#imputed_base %>%   filter(finalhivindex == "P", enrollment_status==FALSE) %>%
#  group_by(sex, sexworker) %>%
#  dplyr::summarise(prev = sum(finalhiv == "P") / sum(finalhiv %in% c("P", "N")),
#                   n = sum(finalhiv %in% c("P", "N")))
#For sensitivity analysis we impute finalhiv based on
# prevalence among fsw partners of positive cases
# lower and upper confidence bounds based on binomial confidence interval

p_list = c(prev_fsw_pt, lower_CI_prev, upper_CI_prev)
sensitivty_analysis_datasets <- lapply(p_list, function(p) {
  run_imputation(
    pt_tobe_imputed = pt_tobe_imputed,
    complete = complete_used,
    rows_to_impute = shuffled_rows,
    p_override = p,
    seed = 2026
  )[["imputed"]] 
})

names(sensitivty_analysis_datasets) <- c("baseline_fsw_df", "low_ci_df", "high_ci_df") 
nrow(complete)

processed_data <- list(
  imputed_base = imputed_base,
  sensitivty_analysis_datasets = sensitivty_analysis_datasets,
  complete = complete
)


sensitivty_analysis_datasets[["high_ci_df"]]  %>%   filter(finalhivindex == "P", enrollment_status==FALSE) %>%
  group_by(sex, sexworker) %>%
  dplyr::summarise(prev = sum(finalhiv == "P") / sum(finalhiv %in% c("P", "N")),
                   n = sum(finalhiv %in% c("P", "N")))



# Save to RDS in the project (adjust path if you want)
processed_path <- here::here("processed_data", "processed_data.rds")
dir.create(dirname(processed_path), showWarnings = FALSE, recursive = TRUE)
saveRDS(processed_data, processed_path)

message("Processed data saved to: ", processed_path)










