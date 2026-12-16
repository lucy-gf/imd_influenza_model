#### RELATIVE CONTRIBUTIONS #### 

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
    file.path("output", "data", "evaluation_data.rds")
  ) #else commandArgs(trailingOnly = TRUE)

set.seed(60)

saving_vector_eval <- as.numeric(c(AGE_STRUCTURE_VARYING,
                                   RISK_PROPS_VARYING,
                                   VACCINE_COV_VARYING,
                                   CONTACT_RATES_VARYING,
                                   IMD_SPLINES_VARYING))

saving_vector_str_eval <- paste(saving_vector_eval, collapse = '')

source(file.path('scripts','setup','colors.R'))
source(file.path('scripts','setup','base_functions.R'))
source(file.path('scripts','seir_model.R'))
source(file.path('scripts','dummy_mcmc','mcmc_functions.R'))
source(file.path('scripts','dummy_mcmc','evaluate','evaluation_functions.R'))

#### LOAD DATA ####

known_pars <- readRDS(.args[6])
years <- known_pars$years

#### POPULATION DATA ####
{
  ## read in population data
  imd_age_pop_reg <- readRDS(.args[1])
  age_labels <- unique(imd_age_pop_reg$age_grp)
  nage <- n_distinct(imd_age_pop_reg$age_grp)
  nimd <- n_distinct(imd_age_pop_reg$imd_quintile)
  imd_age_pop <- imd_age_pop_reg %>% 
    group_by(age_grp, imd_quintile) %>% 
    summarise(pop = sum(pop)) ## aggregate
  imd_age_pop$age_grp <- factor(imd_age_pop$age_grp, levels = age_labels)
  ## ENSURE ALL POP ORDERS ARE IMD THEN AGE
  imd_age_pop <- imd_age_pop %>% 
    arrange(imd_quintile, age_grp)
  broad_ages <- data.table(
    age_grp = age_labels, 
    broad_age = fcn_assign_ages('children','adults','older_adults', age_labels)
  )
  orig_imd_age_pop <- copy(imd_age_pop) %>% rename(orig_pop = pop)
}

if(!AGE_STRUCTURE_VARYING){
  t_pop <- sum(imd_age_pop$pop)
  
  if(COMPARISON_METHOD == 'mean'){
    imd_age_pop <- imd_age_pop %>% group_by(age_grp) %>% mutate(pop = mean(pop))  
  }
  if(COMPARISON_METHOD == 'imd'){
    imd_age_pop <- imd_age_pop %>% 
      select(!pop) %>% 
      left_join(imd_age_pop %>% 
                  filter(imd_quintile == BASE_IMD) %>% 
                  select(!imd_quintile), by = 'age_grp') 
    
    # scale up to preserve total population size
    imd_age_pop <- imd_age_pop %>% 
      mutate(pop = pop/(sum(imd_age_pop$pop)/sum(orig_imd_age_pop$orig_pop)))
  }
  
  if(!all.equal(t_pop, sum(imd_age_pop$pop))){stop('Population sum wrong')}
  
}

#### RISK GROUP DATA ####

{
  vaccinated_data <- known_pars$vaccinated_data
  vaccinated_data$age_grp <- factor(vaccinated_data$age_grp, levels = age_labels)
  vaccinated_data <- vaccinated_data %>% 
    arrange(desc(risk_level), imd_quintile, age_grp)
  
  ## add in pop
  vaccinated_data <- vaccinated_data %>% 
    select(!c(pop, vaccinated_population, effectively_vaccinated_population)) %>% 
    left_join(imd_age_pop, by = c('age_grp','imd_quintile')) 
}

if(!RISK_PROPS_VARYING){
  if(COMPARISON_METHOD == 'mean'){
    vaccinated_data <- vaccinated_data %>% 
      left_join(orig_imd_age_pop, by = c('age_grp','imd_quintile')) %>% 
      group_by(age_grp, start_of_season, subtype, risk_level) %>% 
      mutate(risk_proportion = weighted.mean(x = risk_proportion, w = orig_pop)) %>% 
      select(!orig_pop) %>% ungroup()
  }
  if(COMPARISON_METHOD == 'imd'){
    vaccinated_data <- vaccinated_data %>% 
      select(!risk_proportion) %>% 
      left_join(vaccinated_data %>% filter(imd_quintile == BASE_IMD) %>% 
                  select(age_grp, start_of_season, subtype, risk_level, risk_proportion), 
                by = c('age_grp','start_of_season','subtype','risk_level')) 
  }
}

{
  vaccinated_data <- vaccinated_data %>% 
    mutate(pop = case_when(risk_level == 'high' ~ risk_proportion*pop,
                           risk_level == 'low' ~ (1 - risk_proportion)*pop))

  demography <- vaccinated_data %>% 
    mutate(population = pop) %>% 
    select(age_grp, imd_quintile, risk_level, population, risk_proportion) %>% 
    arrange(desc(risk_level), imd_quintile, age_grp) %>% 
    unique()
  
  tot_pop <- sum(imd_age_pop$pop) ## check population sum is correct
  if(!all.equal(sum(demography$population), tot_pop)){warning('pop not adding up')}
}

#### VACCINATION COVERAGE DATA ####

if(!VACCINE_COV_VARYING){
  if(COMPARISON_METHOD == 'mean'){
    vaccinated_data <- vaccinated_data %>% 
      left_join(orig_imd_age_pop, by = c('age_grp','imd_quintile')) %>% 
      group_by(age_grp, start_of_season, subtype, risk_level) %>% 
      mutate(vaccinated_proportion = weighted.mean(x = vaccinated_proportion, w = orig_pop)) %>% 
      select(!orig_pop) %>% ungroup()
  }
  if(COMPARISON_METHOD == 'imd'){
    vaccinated_data <- vaccinated_data %>% 
      select(!vaccinated_proportion) %>% 
      left_join(vaccinated_data %>% filter(imd_quintile == BASE_IMD) %>% 
                  select(age_grp, start_of_season, subtype, risk_level, vaccinated_proportion), 
                by = c('age_grp','start_of_season','subtype','risk_level')) 
  }
}

{
  risk_vacc_only <- fcn_assign_ages(
    F, T, F, age_labels
  )
  
  vaccinated_data <- vaccinated_data %>% 
    mutate(vaccinated_population = case_when(
      age_grp %in% age_labels[risk_vacc_only] & risk_level == 'low' ~ 0,
      T ~ round(vaccinated_proportion*pop)),
      effectively_vaccinated_population = round(VE_INF*vaccinated_population))
}

#### CONTACT DATA ####
{
  ## read in contact matrix
  contact_matrix_1000 <- readRDS(.args[2])
  contact_matrix <- contact_matrix_1000 %>% 
    group_by(p_imd_q, c_imd_q, p_age_group, c_age_group) %>% 
    summarise(n = mean(n)) ## aggregate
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
  
  per_cap_matrix_45 <- t(t(cm)/imd_age_pop$pop) ## make matrix per capita
  
  ## scale up for both risk groups 
  ## (assuming per capita contacts are independent of risk level)
  pc_cm <- expand_contact_matrix(per_cap_matrix_45)
}

if(!CONTACT_RATES_VARYING){
  stop('Not set up for constant contact rates yet')
}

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
saving_vector_str <- '110100' #unname(unlist(read_csv(gsub('mcmc_posteriors.rds','saving_vec.csv',.args[9]))$saving_vector_str))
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
                              chain_it_id + epidemic + season + year + subtype ~ name, value.var = 'value')

names_uniq <- unique(post_long$name)

years_to_i <- post_wide %>% select(epidemic, year) %>% unique()

#### RUN EPIDS ####

parallel_func <- function(row_id, 
                          true_value = F){
  
  data_in <- if(true_value){
    true_pars_matr
  }else{post_wide}
  
  input_matrix <- data_in[epidemic == subtype_seasons$epidemic[row_id] & subtype == subtype_seasons$subtype[row_id],]
  
  nrow_select <- ifelse(true_value, 1, nrow(input_matrix))
  
  ME <- make_epids(matrix = input_matrix[1:nrow_select, ..names_uniq],
                   i = subtype_seasons$epidemic[row_id],
                   subtype_i = subtype_seasons$subtype[row_id], 
                   timescale = 'seasonal', 
                   splines_varying = IMD_SPLINES_VARYING)
  
  return(ME)
  
}

if(RUN_TRUE_VALUES){
  
  ## with true values
  true_pars_matr <- data.table(epid_pars %>% 
                                 select(epidemic, subtype, name, value) %>% 
                                 pivot_wider(names_from = name, values_from = value))
  
  true_epids <- map(.x = 1:nrow(subtype_seasons),
                    .f = in_parallel(\(x) parallel_func(x, true_value = T)))
  
  true_epids_l <- rbindlist(true_epids)
  
  plot_epid_data(true_epids_l)
  ggsave(gsub('data/evaluation_data.rds', figure_filename('true_outcomes'), .args[length(.args)]),
         width = 24, height = 15)
  
  true_epids_l <- true_epids_l %>% left_join(imd_age_pop %>% mutate(imd_quintile = factor(imd_quintile)), 
                                             by = c('age_grp','imd_quintile'))
}

if(RUN_POSTERIOR_VALUES){
  
  ## with posterior parameter sets
  test_epids <- map(.x = 1:nrow(subtype_seasons),
                    .f = in_parallel(\(x) parallel_func(x)))
  
  test_epids_l <- rbindlist(test_epids)
  
  plot_epid_data(test_epids_l)
  ggsave(gsub('data/evaluation_data.rds', figure_filename('posterior_outcomes'), 
              .args[length(.args)]),
         width = 24, height = 15)
  
  test_epids_l <- test_epids_l %>% left_join(imd_age_pop %>% mutate(imd_quintile = factor(imd_quintile)), 
                                             by = c('age_grp','imd_quintile'))
}

#### SAVE DATA ####

list_outputs <- list()

if(RUN_TRUE_VALUES){
  list_outputs <- list(list_outputs, true_epids_l)
}

if(RUN_POSTERIOR_VALUES){
  list_outputs <- list(list_outputs, test_epids_l)
}

saveRDS(list_outputs, 
        .args[length(.args)])

saveRDS(list_outputs,
        gsub('.rds', paste0('_', 
                            COMPARISON_METHOD, 
                            ifelse(COMPARISON_METHOD == 'imd', BASE_IMD, ''),
                            '_',
                            saving_vector_str_eval, '.rds'), .args[length(.args)]))
