## MCMC PLOTTING ##

#### SETUP ####
suppressMessages(require(ggplot2))
suppressMessages(require(tidyverse))
suppressMessages(require(dplyr))
suppressMessages(require(data.table))
suppressMessages(require(readr))
suppressMessages(require(BayesianTools))
suppressMessages(require(patchwork))
suppressMessages(require(GGally))
suppressMessages(require(parallel))
suppressMessages(require(scales))
options(dplyr.summarise.inform = FALSE) 

.args <- #if (interactive()) c(
  c(file.path("data", "inputs", "imd_age_pop.rds"),
    file.path("data", "inputs", "contact_matrix.rds"),
    file.path("data", "inputs", "subtype_years.rds"),
    file.path("data", "dummy_data", "dummy_infections.rds"),
    file.path("data", "dummy_data", "dummy_surveillance.rds"),
    file.path("data", "dummy_data", "known_parameters.rds"),
    file.path("data", "dummy_data", "unknown_parameters.rds"),
    file.path("data", "dummy_data", "mcmc_true_values.rds"),
    file.path("output", "data", "mcmc_samples.rds"),
    file.path("output", "data", "mcmc_posteriors.rds")
  ) #else commandArgs(trailingOnly = TRUE)

source(file.path('scripts','setup','colors.R'))
source(file.path('scripts','setup','base_functions.R'))
source(file.path('scripts','seir_model.R'))
source(file.path('scripts','dummy_mcmc','mcmc_functions.R'))

set.seed(60)

# manually set for now since flagging introduced
in_string <- '0_100_500_110100'

#### LOAD DATA ####

## read in population data
imd_age_pop_reg <- readRDS(.args[1])
age_labels <- unique(imd_age_pop_reg$age_grp)
nage <- n_distinct(imd_age_pop_reg$age_grp)
nimd <- n_distinct(imd_age_pop_reg$imd_quintile)

## aggregate
imd_age_pop <- imd_age_pop_reg %>% 
  group_by(age_grp, imd_quintile) %>% 
  summarise(pop = sum(pop))

imd_age_pop$age_grp <- factor(imd_age_pop$age_grp, levels = age_labels)

## ENSURE ALL POP ORDERS ARE IMD THEN AGE
imd_age_pop <- imd_age_pop %>% 
  arrange(imd_quintile, age_grp)

broad_ages <- data.table(
  age_grp = age_labels, 
  broad_age = fcn_assign_ages('children','adults','older_adults', age_labels)
)

## read in contact matrix
contact_matrix_1000 <- readRDS(.args[2])

## aggregate
contact_matrix <- contact_matrix_1000 %>% 
  group_by(p_imd_q, c_imd_q, p_age_group, c_age_group) %>% 
  summarise(n = mean(n))

contact_matrix$p_age_group <- factor(contact_matrix$p_age_group,
                                     levels = age_labels)
contact_matrix$c_age_group <- factor(contact_matrix$c_age_group,
                                     levels = age_labels)

## ENSURE ALL POP ORDERS ARE IMD THEN AGE
contact_matrix <- contact_matrix %>% 
  arrange(p_imd_q, c_imd_q,
          p_age_group, c_age_group,)

## into matrix
cm <- contact_matrix %>% ungroup() %>% 
  mutate(p_var = paste0(p_imd_q, '_', p_age_group),
         c_var = paste0(c_imd_q, '_', c_age_group)) %>% 
  select(p_var,c_var,n) %>% 
  pivot_wider(names_from = c_var, values_from = n) %>% 
  select(!p_var) %>% as.matrix()

## make matrix per capita
per_cap_matrix_45 <- t(t(cm)/imd_age_pop$pop)

## scale up for both risk groups 
## (assuming per capita contacts are independent of risk level)
pc_cm <- expand_contact_matrix(per_cap_matrix_45)

#### SUBTYPE-SEASONS #### 
ukhsa_subtype_data <- readRDS(.args[3])
subtype_seasons <- ukhsa_subtype_data %>% 
  mutate(year = as.numeric(substr(season,1,4))) %>% 
  select(season, subtype, year) %>% unique() %>% 
  mutate(epidemic = year - min(year) + 1) %>% 
  group_by(epidemic) %>% mutate(epidemic_of_season = 1:n())

#### TRUE INFECTIONS DATA #### 
true_infections_list <- readRDS(.args[4])

#### SURVEILLANCE DATA #### 
surveillance_data <- readRDS(.args[5])[[1]]
if(nrow(surveillance_data) != nrow(unique(surveillance_data %>% ungroup() %>% 
                                          select(age_grp, imd_quintile, risk_level, week_start)))){
  warning('Surveillance data wrongly indexed')
}

#### KNOWN PARAMETERS #### 
known_pars <- readRDS(.args[6])
years <- known_pars$years

#### UNKNOWN PARAMETERS #### 
unknown_pars <- readRDS(.args[7])

## true epid parameters being fitted
epid_pars <- readRDS(.args[8])

# remove one set of care rates if in a two epidemic season AND care rates are only season-specific
if(!SUBTYPE_SPEC_RATES){
  
  epid_pars <- epid_pars %>% #filter(!(grepl('_rate_', name) & epidemic_of_season == 1)) %>% 
    mutate(joining_name = case_when(grepl('_rate_', joining_name) ~ gsub('_epid_1|_epid_2','',joining_name),
                                    T ~ joining_name),
           name = case_when(grepl('_rate_', name) ~ gsub('_epid_1|_epid_2','',name),
                                    T ~ name))
  
}


#### MCMC SAMPLES #### 
message('\n------------\nLoading MCMC samples\n------------')
source(file.path('scripts','dummy_mcmc','plotting_scripts','load_mcmc_samples.R'))

#### ADD FIXED PARS #### 
message('\n------------\nAdding fixed parameters\n------------')
source(file.path('scripts','dummy_mcmc','plotting_scripts','add_fixed_pars.R'))

#### FILTER #### 
burn_in <- as.numeric(strsplit(number_str, split = '_')[[1]][1])
thinning_value <- as.numeric(strsplit(number_str, split = '_')[[1]][2])
n_samples <- (max(mcmc_samples$iteration) - burn_in)/thinning_value

## print acceptance rates
for(epid in unique(mcmc_samples$epidemic)){
  filt <- mcmc_samples[epidemic == epid,]
  accept_rate <- n_distinct(filt$logposterior)/nrow(filt)
  filt_burned <- filt[iteration > 0.8*max(filt$iteration),]
  accept_rate_burned <- n_distinct(filt_burned$logposterior)/nrow(filt_burned)
  message('Epidemic: ', epid, '\nOverall acceptance rate: ', round(100*accept_rate, 1), 
          '%\nAcceptance rate in last 20% of steps: ', round(100*accept_rate_burned, 1), '%')
}

mcmc_samples_filtered <- if(save_all_flag){
  # reduce whole chain by thinning value
  mcmc_samples[iteration %% thinning_value == 0 &
                 iteration >= burn_in,]
}else{
  # manually burn in
  copy(mcmc_samples)[, iteration := burn_in + iteration*thinning_value]
}

#### ADD R_EFF #### 
message('\n------------\nAdding Reff\n------------')
source(file.path('scripts','dummy_mcmc','plotting_scripts','add_reff.R'))

posterior_cols <- c(posterior_cols, 'Reff_epid_1', 'Reff_epid_2')
plotting_cols <- unique(gsub('_epid_1|_epid_2', '', posterior_cols))

mcmc_samples_filtered_burned <- if(save_all_flag){
  ## filter past burn-in
  mcmc_samples_filtered[iteration > burn_in,]#[, iteration := 1:n_samples, .(chain, epidemic)]
}else{
  copy(mcmc_samples_filtered)
  # mcmc_samples_filtered[iteration > 3e5,] # manually add 100,000 burn in
}

## old code to shorten the chain of another run
# for(i in 1:10){
#   day <- if(i %in% c(3,6)){24}else{25}
#   df <- readRDS(paste0("output/data/0_100_1000/mcmc_samples_INDEX3_CHAIN",i,
#                        "_0_100_1000_2026-11-",day,"_110100.rds"))
#   for(k in 1:3){
#     df[[k]] <- df[[k]][1:500,]
#   }
#   write_rds(df, paste0("output/data/0_100_500/mcmc_samples_INDEX3_CHAIN",i,
#                  "_0_100_500_2026-11-25_110100.rds"))
# }

#### CALCULATE PRIOR DISTRIBUTIONS #### 
message('\n------------\nAdding prior distributions\n------------')
source(file.path('scripts','dummy_mcmc','plotting_scripts','calc_priors.R'))

#### PLOT TRACE, LOG-LIKELIHOOD, DENSITY #### 
message('\n------------\nPlotting posteriors\n------------')
source(file.path('scripts','dummy_mcmc','plotting_scripts','main_mcmc_plots.R'))

#### PAIRWISE PLOTS (NOT RUNNING RN) ####
#source(file.path('scripts','dummy_mcmc','plotting_scripts','pairwise_plots.R'))

#### SAVE DATA ####
message('\n------------\nSaving data\n------------')
write_rds(mcmc_samples_filtered_burned, gsub('.rds',
                                             paste0('_',saving_vector_str,'.rds'),
                                             .args[length(.args)]))
write_csv(data.table(saving_vector_str), 
          gsub('mcmc_posteriors.rds',
               'saving_vec.csv',.args[length(.args)]))

