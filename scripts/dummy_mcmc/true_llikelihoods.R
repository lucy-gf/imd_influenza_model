## MCMC FITTING - UNKNOWN REPORTING RATES ##

#### SETUP ####
suppressMessages(require(ggplot2))
suppressMessages(require(tidyverse))
suppressMessages(require(dplyr))
suppressMessages(require(data.table))
suppressMessages(require(readr))
suppressMessages(require(BayesianTools))
suppressMessages(require(parallel))
options(dplyr.summarise.inform = FALSE) 

## INPUTS TO BE SET ELSEWHERE:
# epidemic_index (1, 2, 3)
# fitting_vec (c(X, X, X, X, X, X)) (X \in c(0, 1))

calc_true_llikelihood <- function(epidemic_index,
                                  fitting_vec){
  
  if(epidemic_index %notin% 1:3)(stop('Epidemic index not in 1:3'))
  if(length(fitting_vec) != 6)(stop('Fitting vec wrong length'))
  
  #### RUN OPTIONS ####
  
  i <- epidemic_index
  chain <- 1
  set.seed(chain)
  
  ## Should high-risk IGPR and IHR be fixed in relation to low-risk?
  RISK_RATIOS_FIXED <- F
  
  # Which parameters will be fitted?
  # (will be fixed at true values if not being fitted)
  
  trans_fit <- as.logical(fitting_vec[1]) # transmissibility
  susc_fit <- as.logical(fitting_vec[2]) # susceptibility (x3)
  init_fit <- as.logical(fitting_vec[3]) # initial infected
  primary_fit <- as.logical(fitting_vec[4]) # IGPRs (x3/6)
  secondary_fit <- as.logical(fitting_vec[5]) # IHRs (x3/6)
  imd_spline_fit <- as.logical(fitting_vec[6]) # IMD splines (x4)
  
  # message(paste0('Parameters fitted: ',
  #                ifelse(trans_fit,'transmissibility, ', ''),
  #                ifelse(susc_fit,'susceptibility, ', ''),
  #                ifelse(init_fit,'initial infected, ', ''),
  #                ifelse(primary_fit,'primary care rates, ', ''),
  #                ifelse(secondary_fit,'secondary care rates, ', ''),
  #                ifelse(imd_spline_fit,'IMD splines', ''),
  #                '\nParameters fixed:',
  #                ifelse(!trans_fit,', transmissibility', ''),
  #                ifelse(!susc_fit,', susceptibility', ''),
  #                ifelse(!init_fit,', initial infected', ''),
  #                ifelse(!primary_fit,', primary care rates', ''),
  #                ifelse(!secondary_fit,', secondary care rates', ''),
  #                ifelse(!imd_spline_fit,', IMD splines', ''),
  #                '\nRisk ratios: ', ifelse(RISK_RATIOS_FIXED,'fixed','unfixed')))
  
  ###########################################################################################
  
  ## SOURCE SETUP SCRIPTS
  source(file.path('scripts','setup','colors.R'))
  source(file.path('scripts','setup','base_functions.R'))
  source(file.path('scripts','seir_model.R'))
  source(file.path('scripts','dummy_mcmc','mcmc_functions.R'))
  
  ###########################################################################################
  
  #### LOAD DATA ####
  
  {
    ## read in population data
    imd_age_pop_reg <- readRDS(file.path("data", "inputs", "imd_age_pop.rds"))
    age_labels <- unique(imd_age_pop_reg$age_grp)
    nage <- n_distinct(imd_age_pop_reg$age_grp)
    nimd <- n_distinct(imd_age_pop_reg$imd_quintile)
    
    broad_ages <- data.table(
      age_grp = age_labels, 
      broad_age = fcn_assign_ages('children','adults','older_adults',age_labels)
    )
    
    ## aggregate
    imd_age_pop <- imd_age_pop_reg %>% 
      group_by(age_grp, imd_quintile) %>% 
      summarise(pop = sum(pop))
    
    imd_age_pop$age_grp <- factor(imd_age_pop$age_grp, levels = age_labels)
    
    ## ENSURE ALL POP ORDERS ARE IMD THEN AGE
    imd_age_pop <- imd_age_pop %>% 
      arrange(imd_quintile, age_grp)
    
    ## read in contact matrix
    contact_matrix_1000 <- readRDS(file.path("data", "inputs", "contact_matrix.rds"))
    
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
    
    ng <- nrow(per_cap_matrix_45)
    ndim <- nrow(pc_cm)
    if(!all.equal(2*ng, ndim)){warning('dimensions not adding up')}
    if(!all.equal(2*nimd*nage, ndim)){warning('dimensions not adding up')}
  }
  
  ## SURVEILLANCE DATA
  surveillance_data <- readRDS(file.path("data", "dummy_data", "dummy_surveillance.rds"))[[1]]
  subtype_seasons <- readRDS(file.path("data", "dummy_data", "dummy_surveillance.rds"))[[2]]
  
  ## KNOWN PARAMETERS
  known_pars <- readRDS(file.path("data", "dummy_data", "known_parameters.rds"))
  years <- known_pars$years
  delays <- c(known_pars$primary_care_delay, known_pars$secondary_care_delay)
  names(delays) <- c('primary','secondary')
  year_i <- years[i]
  season_i <- paste0(year_i, '/', substr(year_i + 1, 3, 4))
  
  n_subtypes <- n_distinct((subtype_seasons %>% filter(season==season_i))$subtype)
  TWO_SUBTYPES <- (n_subtypes == 2)
  
  ## TRUE MCMC VALUES
  mcmc_true_values <- readRDS(file.path("data", "dummy_data", "mcmc_true_values.rds"))
  
  ## ARE IGPRs/IHRs season- or subtype-season specific?
  nrow_pcrcl <- nrow(mcmc_true_values %>% filter(grepl('primary_care_rate_children_low',name)) %>% select(season, value) %>% unique())
  SUBTYPE_SPEC_RATES <- NA
  if(nrow_pcrcl == 3){SUBTYPE_SPEC_RATES <- F}
  if(nrow_pcrcl == 5){SUBTYPE_SPEC_RATES <- T}
  if(is.na(SUBTYPE_SPEC_RATES)){stop('SUBTYPE_SPEC_RATES is NA')}
  
  # filter to this season
  mcmc_true_values <- mcmc_true_values %>% 
    filter(season == season_i, name != 'Reff') 
  
  # remove one set of imd splines if in a two epidemic season
  if(TWO_SUBTYPES){
    mcmc_true_values <- mcmc_true_values %>% filter(!(grepl('imd_spline', name) &
                                                        epidemic_of_season == 1))
  }
  
  # remove one set of care rates if in a two epidemic season AND care rates are only season-specific
  if(!SUBTYPE_SPEC_RATES){
    
    if(TWO_SUBTYPES){ mcmc_true_values <- mcmc_true_values %>% filter(!(grepl('_rate_', name) &
                                                                          epidemic_of_season == 1)) }
    
    mcmc_true_values <- mcmc_true_values %>% 
      mutate(joining_name = case_when(grepl('_rate_', joining_name) ~ gsub('_epid_1|_epid_2','',joining_name),
                                      T ~ joining_name))
  }
  
  if(RISK_RATIOS_FIXED){
    mcmc_true_values <- mcmc_true_values %>% filter(!grepl('_high', name)) 
  }
  
  ## POPULATION DATA
  {
    vaccinated_data_seasonal <- known_pars$vaccinated_data
    vaccinated_data_seasonal$age_grp <- factor(vaccinated_data_seasonal$age_grp, levels = age_labels)
    vaccinated_data_seasonal <- vaccinated_data_seasonal %>% 
      filter(start_of_season == year_i) %>% 
      arrange(subtype, desc(risk_level), imd_quintile, age_grp)
    vaccinated_data_seasonal_no_rep <- vaccinated_data_seasonal %>% 
      filter(subtype == vaccinated_data_seasonal$subtype[1])
    
    ## should be ordered by IMD then age
    if(vaccinated_data_seasonal$imd_quintile[2] != 1){warning('vaccinated_data_seasonal in wrong order')}
    if(vaccinated_data_seasonal$age_grp[2] != age_labels[2]){warning('vaccinated_data_seasonal in wrong order')}
    
    demography <- vaccinated_data_seasonal_no_rep %>% 
      mutate(population = pop) %>% 
      select(age_grp, imd_quintile, risk_level, population, risk_proportion) %>% 
      arrange(desc(risk_level), imd_quintile, age_grp)
    
    ## check population sum is correct
    tot_pop <- sum(imd_age_pop$pop)
    if(!all.equal(sum(demography$population), tot_pop)){warning('pop not adding up')}
  }
  
  # crude estimate of IGPR and IHR
  est_attack_rate <- 0.15
  est_health_ratios <- surveillance_data %>% filter(index == i) %>%
    left_join(known_pars$proportion_observed,
              by = c('age_grp','imd_quintile','risk_level')) %>% 
    ungroup() %>% 
    summarise(primary = sum(primary_care/OS_COVERAGE),
              secondary = sum(secondary_care/OS_COVERAGE)) %>% 
    mutate(pop = sum(demography$population)) %>% 
    summarise(prim = sum(primary/(pop*est_attack_rate)),
              sec = sum(secondary/(pop*est_attack_rate)))
  
  ###########################################################################################
  
  #### PARAMETERS TO FIT ####
  
  # parameter names
  subtype_parameter_names <- c('transmissibility',
                               'children_susceptibility','adults_susceptibility','older_adults_susceptibility',
                               'init_infected')
  care_rate_names <- c('primary_care_rate_children_low','primary_care_rate_adults_low','primary_care_rate_older_adults_low',
                       'primary_care_rate_children_high','primary_care_rate_adults_high','primary_care_rate_older_adults_high',
                       'secondary_care_rate_children_low','secondary_care_rate_adults_low','secondary_care_rate_older_adults_low',
                       'secondary_care_rate_children_high','secondary_care_rate_adults_high','secondary_care_rate_older_adults_high')
  imd_spline_names <- c('imd_spline_primary_1','imd_spline_primary_2','imd_spline_secondary_1','imd_spline_secondary_2')
  
  # if risk ratios are fixed, only 3 parameters to fit for each
  N_IGPR_VARS <- N_IHR_VARS <- ifelse(RISK_RATIOS_FIXED, 3, 6)
  if(RISK_RATIOS_FIXED){
    subtype_parameter_names <- subtype_parameter_names[!grepl('_high', subtype_parameter_names)]
  }
  
  # make pars_to_fit input
  if(SUBTYPE_SPEC_RATES){
    subtype_pars_to_fit <- c(trans_fit,
                             rep(susc_fit, 3),
                             init_fit,
                             rep(primary_fit, N_IGPR_VARS),
                             rep(secondary_fit, N_IHR_VARS))
    
    pars_to_fit <- subtype_pars_to_fit
    names_pars_to_fit <- paste0(c(subtype_parameter_names, care_rate_names), '_epid_1')
    
    if(TWO_SUBTYPES){
      pars_to_fit <- c(pars_to_fit, subtype_pars_to_fit)
      names_pars_to_fit <- c(names_pars_to_fit,
                             paste0(c(subtype_parameter_names, care_rate_names), '_epid_2'))
    }
    
    pars_to_fit <- c(pars_to_fit, rep(imd_spline_fit, 4))
    names_pars_to_fit <- c(names_pars_to_fit, imd_spline_names)
    names(pars_to_fit) <- names_pars_to_fit  
  }else{
    subtype_pars_to_fit <- c(trans_fit,
                             rep(susc_fit, 3),
                             init_fit)
    
    pars_to_fit <- subtype_pars_to_fit
    names_pars_to_fit <- paste0(c(subtype_parameter_names), '_epid_1')
    
    if(TWO_SUBTYPES){
      pars_to_fit <- c(pars_to_fit, subtype_pars_to_fit)
      names_pars_to_fit <- c(names_pars_to_fit,
                             paste0(c(subtype_parameter_names), '_epid_2'))
    }
    
    pars_to_fit <- c(pars_to_fit, rep(primary_fit, N_IGPR_VARS),
                     rep(secondary_fit, N_IHR_VARS),
                     rep(imd_spline_fit, 4))
    names_pars_to_fit <- c(names_pars_to_fit, care_rate_names, imd_spline_names)
    names(pars_to_fit) <- names_pars_to_fit  
  }
  
  ## set true value vector
  if(any(mcmc_true_values$joining_name != names_pars_to_fit)){stop('Names of vectors mismatch')}
  true_values_in <- mcmc_true_values$value 
  if(length(pars_to_fit) != length(true_values_in)){stop('True value vector wrong length!')}
  true_values_in[pars_to_fit] <- NA
  names(true_values_in) <- names_pars_to_fit
  
  ###########################################################################################
  
  #### SETUP MCMC - DOESN'T MATTER FOR TRUE LLIKELIHOOD ####
  burn_in <- 0
  thinning_value <- 1
  n_samples <- 1
  save_all_flag <- F
  
  ###########################################################################################
  
  #### SAVE TRUE LOG_LIKELIHOOD ####
  
  # pars_to_fit_ALL_TRUE <- rep(T, length(pars_to_fit))
  # names(pars_to_fit_ALL_TRUE) <- names(pars_to_fit)
  
  true_log_likelihood <- run_mcmc_inference(
    demography_input = demography,
    vaccinated_input = vaccinated_data_seasonal,
    subtype_season = subtype_seasons %>% filter(season == season_i),
    cm_input = pc_cm,
    epidemic_to_fit = surveillance_data %>% filter(index == i),
    epid_periods = known_pars$epid_periods,
    coverage_rates = known_pars$proportion_observed,
    care_delays = delays,
    initial_parameters = mcmc_true_values$value[pars_to_fit],
    save_all = save_all_flag,
    parameters_to_fit = pars_to_fit,
    true_values = true_values_in,
    subtype_spec_rates = SUBTYPE_SPEC_RATES,
    n_samples = n_samples,
    nburn = burn_in,
    thinning = thinning_value,
    n_chains = 1,
    txt_output = paste0(i, '_', chain),
    manual_print_mod = 1000,
    return_pars_llikelihood = T
  )
  
  return(true_log_likelihood)
  
}



