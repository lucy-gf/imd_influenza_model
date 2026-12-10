#### RUN FITTED EPIDEMICS #### 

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
    file.path("output", "data", "mcmc_posteriors.rds"),
    file.path("output", "data", "posterior_epidemics.rds")
  ) #else commandArgs(trailingOnly = TRUE)

source(file.path('scripts','setup','colors.R'))
source(file.path('scripts','setup','base_functions.R'))
source(file.path('scripts','seir_model.R'))
source(file.path('scripts','dummy_mcmc','mcmc_functions.R'))

set.seed(60)

figure_filename <- function(string){
  paste0('figures/dummy_mcmc/epidemics/',string,'_',saving_vector_str,'.png')
}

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
surveillance_data_list <- readRDS(.args[5])
surveillance_data <- surveillance_data_list[[1]]
if(nrow(surveillance_data) != nrow(unique(surveillance_data %>% ungroup() %>% 
                                          select(age_grp, imd_quintile, risk_level, week_start)))){
  warning('Surveillance data wrongly indexed')
}
surveillance_data_subtype <- surveillance_data_list[[2]]

#### KNOWN PARAMETERS #### 
known_pars <- readRDS(.args[6])
years <- known_pars$years

vaccinated_data <- known_pars$vaccinated_data
vaccinated_data$age_grp <- factor(vaccinated_data$age_grp, levels = age_labels)
vaccinated_data <- vaccinated_data %>% 
  arrange(desc(risk_level), imd_quintile, age_grp)

demography <- vaccinated_data %>% 
  mutate(population = pop) %>% 
  select(age_grp, imd_quintile, risk_level, population, risk_proportion) %>% 
  arrange(desc(risk_level), imd_quintile, age_grp) %>% 
  unique()

## check population sum is correct
tot_pop <- sum(imd_age_pop$pop)
if(!all.equal(sum(demography$population), tot_pop)){warning('pop not adding up')}

#### UNKNOWN PARAMETERS #### 
unknown_pars <- readRDS(.args[7])

## true epid parameters being fitted
epid_pars <- readRDS(.args[8])

# data frame helpful for merging parameters later
par_name_df <- epid_pars %>% 
  mutate(joining_name = case_when(grepl('epid_', joining_name) ~ joining_name, 
                              T ~ paste0(joining_name, '_epid_', epidemic_of_season))) %>% 
  select(epidemic, season, subtype, year, name, par_name, joining_name) %>% unique() %>% 
  rename(variable = joining_name) 

#### LOAD IN MCMC POSTERIOR DATA ####
saving_vector_str <- unname(unlist(read_csv(gsub('mcmc_posteriors.rds','saving_vec.csv',.args[9]))$saving_vector_str))
mcmc_samples_filtered_burned <- data.table(readRDS(gsub('.rds',paste0('_',saving_vector_str,'.rds'),.args[9])))

mcmc_samples_filtered_burned[, iteration := 1:nrow(.SD), .(chain, epidemic)] # reset iterations

admin_cols <- c('logposterior','loglikelihood','logprior','gp_likelihood','hospital_likelihood','subtype_likelihood',
                'chain','iteration','epidemic')
posterior_cols <- colnames(mcmc_samples_filtered_burned)[colnames(mcmc_samples_filtered_burned) %notin% admin_cols]

## run for final 10 posterior sets (of each job & chain)
iters_uniq <- unique(mcmc_samples_filtered_burned$iteration)
n_iters_uniq <- length(iters_uniq)
iters_select <- iters_uniq[(n_iters_uniq - 9):n_iters_uniq]
mcmc_samples_f_f <- mcmc_samples_filtered_burned[iteration %in% iters_select, ]

# make unique IDs across multiple seasons
mcmc_samples_f_f[, chain_it_id := paste0(chain, '_', iteration)]
mcmc_samples_f_f[, c('job','chain','iteration') := NULL]

# remove high risk if this wasn't fitted
RISK_RATIOS_FIXED <- 1 - any(grepl('high',colnames(mcmc_samples_f_f)))
if(RISK_RATIOS_FIXED){
  par_name_df <- par_name_df %>% filter(!grepl('high',name))
}

# are IGPRs and IHRs subtype-specific?
SUBTYPE_SPEC_RATES <- any(grepl('high_epid_1',colnames(mcmc_samples_f_f)))

# removing any subtype-seasons which don't align with true data
# (i.e. don't care about epidemic 2 in 2025)

mcmc_samples_f_f <- mcmc_samples_f_f %>% select(!contains('log')) %>% select(!contains('likelihood'))
admin_cols <- c('chain_it_id','epidemic')

post_long <- melt.data.table(mcmc_samples_f_f, 
                             id.vars = admin_cols)

double_up_str <- 'imd_spline'
if(!SUBTYPE_SPEC_RATES){double_up_str <- paste0(double_up_str, '|care_rate_')}
post_long_var_1 <- post_long[variable %like% double_up_str]
post_long_var_2 <- post_long[variable %like% double_up_str & epidemic != 3]
post_long_var <- rbind(post_long_var_1[, variable := paste0(variable, '_epid_1')],
                       post_long_var_2[, variable := paste0(variable, '_epid_2')])
post_long <- rbind(post_long[!(variable %like% double_up_str)], post_long_var)

post_long <- post_long[par_name_df[par_name_df$epidemic %in% unique(mcmc_samples_f_f$epidemic),], 
                                                   on = c('epidemic','variable')]

# make wide again
post_wide <- dcast.data.table(post_long,
                              logposterior + loglikelihood + logprior + chain_it_id + 
                                epidemic + season + year + subtype ~ name, value.var = 'value')

#### RUN EPIDEMICS ####
source(file.path('scripts','dummy_mcmc','plotting_scripts','run_posterior_epids.R'))

#### IHRs AND IGPRs ####
source(file.path('scripts','dummy_mcmc','plotting_scripts','posterior_igprs_ihrs.R'))

#### FORMAT AND SAVE EPIDEMICS ####
source(file.path('scripts','dummy_mcmc','plotting_scripts','format_epidemics.R'))

#### PLOT FITTED EPIDEMICS #### 
source(file.path('scripts','dummy_mcmc','plotting_scripts','plot_fitted_infections.R'))
source(file.path('scripts','dummy_mcmc','plotting_scripts','plot_fitted_subtypes.R'))
source(file.path('scripts','dummy_mcmc','plotting_scripts','plot_fitted_surveillance.R'))

