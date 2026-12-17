
#### MCMC FUNCTIONS ####

TEXT_SAVE_DIR <- file.path('mcmc_output')
if(!dir.exists(TEXT_SAVE_DIR)){dir.create(TEXT_SAVE_DIR)}

## MCMC FITTING ##
run_mcmc_inference <- function(
    demography_input, 
    vaccinated_input,
    subtype_season,
    cm_input, 
    epidemic_to_fit, 
    epid_periods,
    coverage_rates,
    care_delays,
    initial_parameters,
    save_all = F,
    parameters_to_fit,
    true_values,
    subtype_spec_rates,
    n_samples, 
    nburn, 
    thinning,
    n_chains,
    n_cores = 1,
    txt_output = NULL,
    manual_print_mod = NULL,
    return_pars_llikelihood = F # just return the log-likelihood of initial_parameters
) {
  
  ## SET UP DATA FRAMES ETC. ##
  broad_ages <- data.table(
    age_grp = age_labels, 
    broad_age = fcn_assign_ages('children','adults','older_adults',age_labels)
  )
  epidemic_dt <- as.data.table(epidemic_to_fit)
  coverage_rates$imd_quintile <- factor(coverage_rates$imd_quintile)
  n_subtypes <- n_distinct(subtype_season$subtype)
  length_n_pars <- if(!is.null(nrow(initial_parameters))){ncol(initial_parameters)}else{
    length(initial_parameters)
  }

  n_pars_per_subtype <- sum(parameters_to_fit[!grepl('imd_spline',names(parameters_to_fit))])/n_subtypes
  
  # which parameters are being fitted? 
  trans_fitted <- parameters_to_fit['transmissibility_epid_1']
  susc_fitted <- parameters_to_fit['children_susceptibility_epid_1']
  init_fitted <- parameters_to_fit['init_infected_epid_1']
  primary_fitted <- if(subtype_spec_rates){parameters_to_fit['primary_care_rate_children_low_epid_1']}else{
    parameters_to_fit['primary_care_rate_children_low']
  }
  secondary_fitted <- if(subtype_spec_rates){parameters_to_fit['secondary_care_rate_children_low_epid_1']}else{
    parameters_to_fit['secondary_care_rate_children_low']
  }
  imd_splines_fitted <- parameters_to_fit['imd_spline_primary_1']
  
  RISK_RATIOS_FIXED <- !any(grepl('_high', names(parameters_to_fit)))
  N_IGPR_VARS <- N_IHR_VARS <- ifelse(RISK_RATIOS_FIXED, 3, 6)
  
  # DEzs sampler will require 3 chains
  n_pop_internal <- 3
    
  ll_call_count <- 0
  ll_total_calls <- nburn + n_samples*thinning
  mod_val <- if(!is.null(manual_print_mod)){manual_print_mod}else{
    if (ll_total_calls < 100) 10 else if (ll_total_calls < 2000) 100 else 1000
  }
  
  txt_out <- file.path('mcmc_output',paste0('index_',txt_output,'.txt'))
  pars_out <- file.path('mcmc_output',paste0('pars_index_',txt_output,'.rds'))
  
  LLcache <- new.env(hash = TRUE, parent = emptyenv())
  
  make_key <- function(par) paste(sprintf("%.15g", par), collapse = "_")
  
  # Define the log likelihood function
  single_ll <- function(pars) {
    
    # merge the proposed parameters (pars) with the true values for parameters
    # not being fitted (true_values) to make one vector of fixed length 
    # (length only depends on n_subtypes and RISK_RATIOS_FIXED)
    pars_merged <- rep(NA, length(parameters_to_fit))
    par_k <- 1 # tracker of where in parameter vector to take from
    for(k in 1:length(pars_merged)){
      if(parameters_to_fit[k]){
        pars_merged[k] <- pars[par_k]; par_k <- par_k + 1
      }else{
        pars_merged[k] <- true_values[k]
      }
    }
    
    # how many parameters TOTAL
    n_pars_merged_per_subtype <- if(subtype_spec_rates){
      length(parameters_to_fit[!grepl('imd_spline',names(parameters_to_fit))])/n_subtypes  
    }else{
      length(parameters_to_fit[!grepl('imd_spline|_rate_',names(parameters_to_fit))])/n_subtypes
    }
    
    # what subtypes to fit?
    epidemic_1 <- unique(subtype_season$subtype)[1]
    epidemic_2 <- ifelse(n_subtypes < 2, NA, unique(subtype_season$subtype)[2])
    
    ##----------------------------##
    #### PARAMETERS: EPIDEMIC 1 ####
    ##----------------------------##
    
    transmissibility_1 <- pars_merged[1]
     
    susceptibility_vec_1 <- fcn_assign_ages(
      pars_merged[2],
      pars_merged[3],
      pars_merged[4],
      age_labels
    )
    
    init_infected_1 <- 10^(pars_merged[5])
    
    # select IGPR and IHR vars 
    care_pars_start <- ifelse(subtype_spec_rates, 6, n_subtypes*n_pars_merged_per_subtype + 1)
    care_rate_df_1 <- if(RISK_RATIOS_FIXED){
      # only low risk
      data.frame(
        broad_age = rep(unique(broad_ages$broad_age), 1),
        risk_level = 'low',
        primary_care = pars_merged[care_pars_start:(care_pars_start + N_IGPR_VARS - 1)],
        secondary_care = pars_merged[(care_pars_start + N_IGPR_VARS):(care_pars_start + 2*N_IGPR_VARS - 1)])
      }else{
        # low and high risk
        data.frame(
          broad_age = rep(unique(broad_ages$broad_age), 2),
          risk_level = rep(c('low','high'), each = n_distinct(broad_ages$broad_age)),
          primary_care = pars_merged[care_pars_start:(care_pars_start + N_IGPR_VARS - 1)],
          secondary_care = pars_merged[(care_pars_start + N_IGPR_VARS):(care_pars_start + 2*N_IGPR_VARS - 1)]
        )
    }
    care_rate_age_df_1 <- data.table(cross_join(
      care_rate_df_1,
      broad_ages))[broad_age.x == broad_age.y,]
    care_rate_age_df_1[, c('broad_age.x','broad_age.y') := NULL]
    
    n_tot <- length(pars_merged)
    imd_spline_pars <- data.table(
      primary = pars_merged[(n_tot - 3):(n_tot - 2)],
      secondary = pars_merged[(n_tot - 1):(n_tot)]
    )
    rel_imd_rep_rates <- data.frame(imd_quintile = 1:5,
                                    rel_primary_rates = imd_spline(imd_spline_pars$primary),
                                    rel_secondary_rates = imd_spline(imd_spline_pars$secondary))
    
    reporting_rates_1 <- cross_join(
      care_rate_age_df_1,
      rel_imd_rep_rates
    ) %>% 
      mutate(primary_care = primary_care*rel_primary_rates,
             secondary_care = secondary_care*rel_secondary_rates) %>% 
      select(!c(rel_primary_rates, rel_secondary_rates))
    
    reporting_dt_1 <- as.data.table(reporting_rates_1)
    reporting_long_1 <- melt(reporting_dt_1,
                             measure.vars = c('primary_care', 'secondary_care'),
                             variable.name = 'setting',
                             value.name = 'rate')
    
    # any out-of-bounds proposals slipping past the prior
    if(any(is.na(pars_merged)) || 
       transmissibility_1 < min_trans || 
       sum(susceptibility_vec_1 < min_susc) > 0  || sum(susceptibility_vec_1 > max_susc) > 0 ||
       init_infected_1 < 0 || init_infected_1 > min(demography_input$population) ) {
      return(-Inf)
    }
    
    if(n_subtypes == 2){
      
      ##----------------------------##
      #### PARAMETERS: EPIDEMIC 2 ####
      ##----------------------------##
      
      transmissibility_2 <- pars_merged[1 + n_pars_merged_per_subtype]
      
      susceptibility_vec_2 <- fcn_assign_ages(
        pars_merged[2 + n_pars_merged_per_subtype],
        pars_merged[3 + n_pars_merged_per_subtype],
        pars_merged[4 + n_pars_merged_per_subtype],
        age_labels
      )
      
      init_infected_2 <- 10^(pars_merged[5 + n_pars_merged_per_subtype])
      
      # select IGPR and IHR vars 
      if(subtype_spec_rates){
        care_pars_start <- ifelse(subtype_spec_rates, 6, n_subtypes*n_pars_merged_per_subtype + 1) + n_pars_merged_per_subtype
        care_rate_df_2 <- if(RISK_RATIOS_FIXED){
          # only low risk
          data.frame(
            broad_age = rep(unique(broad_ages$broad_age), 1),
            risk_level = 'low',
            primary_care = pars_merged[care_pars_start:(care_pars_start + N_IGPR_VARS - 1)],
            secondary_care = pars_merged[(care_pars_start + N_IGPR_VARS):(care_pars_start + 2*N_IGPR_VARS - 1)])
        }else{
          # low and high risk
          data.frame(
            broad_age = rep(unique(broad_ages$broad_age), 2),
            risk_level = rep(c('low','high'), each = n_distinct(broad_ages$broad_age)),
            primary_care = pars_merged[care_pars_start:(care_pars_start + N_IGPR_VARS - 1)],
            secondary_care = pars_merged[(care_pars_start + N_IGPR_VARS):(care_pars_start + 2*N_IGPR_VARS - 1)]
          )
        }
        care_rate_age_df_2 <- data.table(cross_join(
          care_rate_df_2,
          broad_ages))[broad_age.x == broad_age.y,]
        care_rate_age_df_2[, c('broad_age.x','broad_age.y') := NULL]
      }else{
        care_rate_age_df_2 <- copy(care_rate_age_df_1)
      }
      
      reporting_rates_2 <- cross_join(
        care_rate_age_df_2,
        rel_imd_rep_rates
      ) %>% 
        mutate(primary_care = primary_care*rel_primary_rates,
               secondary_care = secondary_care*rel_secondary_rates) %>% 
        select(!c(rel_primary_rates, rel_secondary_rates))
      
      reporting_dt_2 <- as.data.table(reporting_rates_2)
      reporting_long_2 <- melt(reporting_dt_2,
                               measure.vars = c('primary_care', 'secondary_care'),
                               variable.name = 'setting',
                               value.name = 'rate')
      
      # any out-of-bounds proposals slipping past the prior
      if(any(is.na(pars_merged)) || 
         transmissibility_2 < min_trans || 
         sum(susceptibility_vec_2 < min_susc) > 0  || sum(susceptibility_vec_2 > max_susc) > 0 ||
         init_infected_2 < 0 || init_infected_2 > min(demography_input$population) ) {
        return(-Inf)
      }
      
    }
    
    ##-----------------------##
    #### EPIDEMIC FUNCTION ####
    ##-----------------------##
    
    produce_epi_data <- function(k){
      
      epid_subtype <- get(paste0('epidemic_', k))
      
      vaccinated_subtype <- vaccinated_input[vaccinated_input$subtype == epid_subtype, ]
      pop_vaccinated <- vaccinated_subtype$vaccinated_population
      VE_INF <- vaccinated_subtype$VE_INF
      
      init_infected_vec <- (demography_input$population - pop_vaccinated)*get(paste0('init_infected_', k))/
        (sum(demography_input$population)-sum(pop_vaccinated))
      
      run_A_shorter <- F
      t_end_in <- if(run_A_shorter){
        if(epid_subtype == 'B'){300}else{250}
      }else{300}
      
      time_series <- run_model(
        pop = demography_input$population,
        I0 = init_infected_vec,
        vacc_cov = pop_vaccinated,
        ve_inf = VE_INF,
        cm = cm_input,
        trans = get(paste0('transmissibility_', k)),
        susc = get(paste0('susceptibility_vec_', k)),
        lat_per = epid_periods[1],
        inf_per = epid_periods[2],
        t_end = t_end_in
      )
      
      if(run_A_shorter & epid_subtype != 'B'){
        add_time_series <- time_series[t %in% 1:50,]
        add_time_series[, t := t + 250][, infections := 0]
        time_series <- rbind(time_series, add_time_series)
        setorder(time_series, 'age_grp','imd_quintile','risk_level','vaccinated')
      }
      
      ## add start date (using first of september throughout)
      start_of_epidemic <- as.Date(paste0('01-09-',year(epidemic_dt$week_start[1])), format = '%d-%m-%Y')
      time_series <- time_series[, date := start_of_epidemic + t] ## add date
      time_series[, t := NULL]
      
      if(any(is.na(time_series))) return(-Inf)
      
      weekly_infections <- time_series[, .(infections = sum(infections)), by = .(date)]$infections
      
      # Calculate value of OBSERVED infections 
      coverage_rates$imd_quintile <- factor(coverage_rates$imd_quintile,
                                            levels = unique(coverage_rates$imd_quintile))
      time_series <- time_series[coverage_rates, on = c('age_grp','imd_quintile','risk_level')]
      time_series_fit <- time_series[, .(infections = sum(OS_COVERAGE*infections)),
                                     by = .(date, age_grp, imd_quintile, risk_level, vaccinated)]
      time_series_fit[, imd_quintile := as.numeric(imd_quintile)]
      
      if(any(is.na(time_series_fit))) return(-Inf)
      
      setorder(time_series_fit, age_grp, imd_quintile, risk_level, vaccinated)
      
      # Aggregate to weekly and join with surveillance data
      time_series_fit[, week_start := last_monday(date)]
      time_series_weekly <- time_series_fit[, .(infections = sum(infections)), 
                                            by = .(week_start, age_grp, imd_quintile, risk_level, vaccinated)]
      
      # select IGPR and IHR data
      reporting_data <- get(paste0('reporting_long_', k))
      
      # if in RISK_RATIOS_FIXED, need to manually produce reporting_data for high risk
      # this is kind of messed up so put in a break error here
      if(RISK_RATIOS_FIXED){
        stop('risk_ratios_fixed not set up correctly')
        attack_rates <- time_series_weekly[broad_ages, on = 'age_grp']
        attack_rates <- attack_rates[, .(infections = sum(infections)), 
                                     by = .(broad_age, risk_level)]
        attack_rates <- attack_rates[demography_input[broad_ages, on = 'age_grp'][, .(population = sum(population)), 
                                                                                  by = .(broad_age, risk_level)], on = c('broad_age','risk_level')]
        attack_rates[, attack_rate := infections/population][, risk_level := paste0(risk_level, '_AR')]
        attack_rates_w <- dcast(attack_rates, value.var = 'attack_rate',
                                broad_age ~ risk_level)
        GPH_rates <- melt(epidemic_dt, 
                          measure.vars = c('primary_care', 'secondary_care'),
                          variable.name = 'setting', 
                          value.name = 'observations'
        )[broad_ages, on = 'age_grp'][, .(observations = sum(observations)), 
                                      by = c('broad_age','risk_level','setting')]
        GPH_rates <- GPH_rates[demography_input[broad_ages, on = 'age_grp'][, .(population = sum(population)),
                                                                            by = .(broad_age, risk_level)], on = c('broad_age','risk_level')]
        GPH_rates[, GPH_rate := observations/population][, risk_level := paste0(risk_level, '_GPH')]
        GPH_rates_w <- dcast(GPH_rates, value.var = 'GPH_rate',
                             broad_age + setting ~ risk_level)
        GPH_rates_w <- GPH_rates_w[attack_rates_w, on = 'broad_age'] 
        GPH_rates_w[, multiplier := (low_AR*high_GPH)/(low_GPH*high_AR)]
        
        # merge 
        reporting_data_high <- copy(reporting_data)[broad_ages, on = 'age_grp']
        reporting_data_high <- reporting_data_high[, risk_level := 'high'][GPH_rates_w[, c('broad_age','setting','multiplier')], on = c('broad_age','setting')]
        reporting_data_high <- reporting_data_high[, rate := rate*multiplier][, c('broad_age','multiplier') := NULL]
        
        ## FOR NOW, IF RATE > 1 FIX RATE = 1
        reporting_data_high[rate > 1, rate := 1]
        
        reporting_data <- rbind(reporting_data, reporting_data_high)
      }
      
      # Join reporting rates (make primary and secondary care versions)
      time_series_long <- merge(rbind(cbind(time_series_weekly, setting = unique(reporting_data$setting)[1]),
                                      cbind(time_series_weekly, setting = unique(reporting_data$setting)[2])), 
                                reporting_data,
                                by = colnames(reporting_data)[colnames(reporting_data) != 'rate'],
                                all.x = TRUE)
      
      # Scale down hospitalisation rate for those ineffectively vaccinated
      # (VE_HOSP must be geq VI_INF)
      time_series_long <- merge(time_series_long, 
                                vaccinated_subtype[start_of_season == year(start_of_epidemic), 
                                                   c('age_grp','imd_quintile','risk_level','VE_INF','VE_HOSP')],
                                by = c('age_grp','imd_quintile','risk_level'),
                                all.x = TRUE)
      time_series_long[
        VE_HOSP >= VE_INF & vaccinated & setting == 'secondary_care', rate := rate*((1 - VE_HOSP)/(1 - VE_INF))
      ]
      
      time_series_long[, c('VE_HOSP','VE_INF') := NULL]
      
      # Validate reporting rates
      if(any(is.na(time_series_long$rate))) return(-Inf)
      if(any(time_series_long$rate < 0 | time_series_long$rate > 1)) return(-Inf)
      
      # Aggregate over vaccination status into a mean number of cases per {group x setting}
      # (as the rate varies between vaccinated/unvaccinated, but observations are not vaccination-specific)
      time_series_agg <- time_series_long[, .(expected_cases = sum(infections*rate)),
                                          by = list(age_grp, imd_quintile, risk_level, setting, week_start)
      ]
      
      return(list(weekly_infections, 
                  time_series_agg))
      
    }
    
    if(n_subtypes == 2){
      
      ##--------------------------------##
      #### RUNNING MULTIPLE EPIDEMICS ####
      ##--------------------------------##
      
      epi_data_1 <- produce_epi_data(1)
      epi_data_2 <- produce_epi_data(2)
      
      # return -Inf if fails
      if(!is.list(epi_data_1) | !is.list(epi_data_2)) return(-Inf)
      
      weekly_proportions <- data.table(
        date_formatted = as.Date(paste0('01-09-',year(epidemic_to_fit$week_start[1])), format = '%d-%m-%Y') +
          1:length(epi_data_1[[1]]),
        modelled_infections = (epi_data_1[[1]] + epi_data_2[[1]]),
        modelled_proportion = epi_data_1[[1]]/(epi_data_1[[1]] + epi_data_2[[1]])
      ) %>% drop_na() %>% 
        ## IF 0, CHANGE TO VERY LOW NUMBER TO AVOID -INF LOG-LIKELIHOOD
        ## IF 1, CHANGE TO VERY HIGH NUMBER TO AVOID -INF LOG-LIKELIHOOD
        mutate(
          min_modelled_proportion = min(modelled_proportion[modelled_proportion != 0]),
          max_modelled_proportion = max(modelled_proportion[modelled_proportion != 1]),
          modelled_proportion = case_when(
            modelled_proportion == 0 ~ min_modelled_proportion/1e3,
            modelled_proportion == 1 ~ 1 - (1 - max_modelled_proportion)/1e3,
            T ~ modelled_proportion
        )) %>% select(!c(min_modelled_proportion, max_modelled_proportion))
      
      weekly_true_proportions <- subtype_season %>% filter(subtype == epidemic_1) %>% 
        rename(epidemic_1_positive = value) %>% 
        select(date_formatted, proportion, total_flu, epidemic_1_positive)
      
      weekly_props <- weekly_true_proportions %>% 
        left_join(weekly_proportions, by = 'date_formatted') %>% drop_na()
      
      # Merge subtype-specific data and aggregate
      MODELLED_EPI <- rbind(epi_data_1[[2]], epi_data_2[[2]])[, .(expected_cases = sum(expected_cases)),
                                                              by = list(age_grp, imd_quintile, risk_level, setting, week_start)]
      
    }else{
      
      ##-----------------------------##
      #### RUNNING SINGLE EPIDEMIC ####
      ##-----------------------------##
      
      epi_data_1 <- produce_epi_data(1)
    
      # return -Inf if fails
      if(!is.list(epi_data_1)) return(-Inf)
      
      MODELLED_EPI <- epi_data_1[[2]]
      
    }
    
    # Pivot observed data longer
    observed_data <- melt(epidemic_dt, 
                          measure.vars = c('primary_care', 'secondary_care'),
                          variable.name = 'setting', 
                          value.name = 'observations')
    
    ## Shift observations by the care delays
    observed_data <- rbind(observed_data[setting=='primary_care'][,
                                                                  observations := shift(observations, n = -care_delays['primary'], fill = 0),
                                                                  by = .(age_grp, imd_quintile, risk_level, index)],
                           observed_data[setting=='secondary_care'][,
                                                                    observations := shift(observations, n = -care_delays['secondary'], fill = 0),
                                                                    by = .(age_grp, imd_quintile, risk_level, index)])
    
    # Merge with observed data
    time_series_joint <- merge(MODELLED_EPI, 
                               observed_data,
                               by = c('age_grp', 'imd_quintile', 'week_start', 'risk_level', 'setting'), 
                               all.x = F)
    
    # Add 1e-10 where time_series_joint$expected_cases is 0
    time_series_joint[expected_cases == 0, expected_cases := 1e-10]
    
    if(F){
      time_series_joint %>% ## plot {observations} against {infections x reporting rates}
        mutate(imd_quintile = paste0('IMD ', imd_quintile)) %>% 
        ggplot() + theme_bw() +
        geom_line(aes(week_start,expected_cases, lty=risk_level, col=setting, group=interaction(setting, risk_level))) +
        geom_point(aes(week_start,observations, shape=risk_level, col=setting, group=interaction(setting, risk_level)), alpha = 0.4) +
        facet_grid(age_grp ~ imd_quintile, scales = 'free')
    }
    
    time_series_primary <- time_series_joint[setting == 'primary_care',]
    time_series_secondary <- time_series_joint[setting == 'secondary_care',]
    
    # Vectorised log likelihood, primary care
    ll_1 <- sum(dpois(
      x    = time_series_primary$observations,
      lambda = time_series_primary$expected_cases,
      log  = TRUE
    ), na.rm = TRUE)
    
    # Vectorised log likelihood, secondary care
    ll_2 <- sum(dpois(
      x    = time_series_secondary$observations,
      lambda = time_series_secondary$expected_cases,
      log  = TRUE
    ), na.rm = TRUE)
    
    if(n_subtypes == 2){
      
      # Vectorised log-likelihood, subtype proportions
      ll_3 <- sum(dbinom(
        x    = weekly_props$epidemic_1_positive,
        size = weekly_props$total_flu,
        p    = weekly_props$modelled_proportion,
        log  = TRUE
      ), na.rm = TRUE)
      
    }else{ ll_3 <- 0 }
    
    assign(make_key(pars), c(ll_1, ll_2, ll_3), envir = LLcache)
    
    total_ll <- ll_1 + ll_2 + ll_3
    
    if(is.nan(total_ll) | is.infinite(total_ll)) return(-Inf)
    
    return(total_ll)
    
  }
  
  llikelihood <- function(pars) {
    
    if (is.matrix(pars)) {
      
      res <- parallel::mclapply(
        seq_len(nrow(pars)),
        function(j) single_ll(pars[j, ]),
        mc.cores = n_cores
      )
      llikelihood_pars <- unlist(res)
      
    } else {
      llikelihood_pars <- single_ll(pars)
    }
    
    if (ll_call_count == 0) { ll_start_time <<- Sys.time() }
    ll_call_count <<- ll_call_count + 1
    if (ll_call_count %% mod_val == 0) {
      now_time <- Sys.time()
      elapsed   <- as.numeric(difftime(now_time, ll_start_time, units = 'mins'))
      rate      <- ll_call_count / elapsed
      remaining <- (ll_total_calls - ll_call_count) / rate
      writeLines(sprintf(
        "INDEX %s: Generation %d / %d (%.1f%%) | Elapsed: %.1f min \n 
        Est. remaining: %.1f min | Time per 1000 iterations: %.1f min \n  
        Last updated: %s | Log-likelihood: %f",
        txt_output, ll_call_count, ll_total_calls,
        100 * ll_call_count / ll_total_calls, elapsed, remaining, 1000 / rate, 
        as.character(now_time), llikelihood_pars
      ), txt_out)
      write_rds(pars, pars_out)
    }
    
    return(llikelihood_pars)
    
  }
  
  llprior <- function(pars) {
    
    names(pars) <- names(parameters_to_fit)[parameters_to_fit]
    
    susceptibility_vec_1 <- unname(if(susc_fitted){fcn_assign_ages(
      pars['children_susceptibility_epid_1'],
      pars['adults_susceptibility_epid_1'],
      pars['older_adults_susceptibility_epid_1'],
      age_labels
    )}else{fcn_assign_ages(
      true_values['children_susceptibility_epid_1'],
      true_values['adults_susceptibility_epid_1'],
      true_values['older_adults_susceptibility_epid_1'],
      age_labels
    )})
    
    trans_1 <- ifelse(trans_fitted, pars['transmissibility_epid_1'], true_values['transmissibility_epid_1'])
    
    init_1 <- ifelse(init_fitted, pars['init_infected_epid_1'], true_values['init_infected_epid_1'])
    
    R0_1 <- R0_func(susceptibility = susceptibility_vec_1,
                    inf_period = epid_periods[2],
                    beta_in = trans_1,
                    cm_in = cm_input,
                    per_capita = T,
                    population_vector = demography_input$population)
   
    if(subtype_spec_rates){
      reporting_prim_vec_1 <- which(grepl('primary_care_rate', names(pars)) & grepl('epid_1', names(pars)))
      reporting_sec_vec_1 <- which(grepl('secondary_care_rate', names(pars)) & grepl('epid_1', names(pars)))
      
      reporting_prim_pars_1 <- if(primary_fitted){pars[reporting_prim_vec_1]}else{
        true_values[grepl('primary_care_rate', names(true_values)) & grepl('epid_1', names(true_values))]
      }
      reporting_sec_pars_1 <- if(secondary_fitted){pars[reporting_sec_vec_1]}else{
        true_values[grepl('secondary_care_rate', names(true_values)) & grepl('epid_1', names(true_values))]
      }
    }else{
      reporting_prim_vec_1 <- which(grepl('primary_care_rate', names(pars)))
      reporting_sec_vec_1 <- which(grepl('secondary_care_rate', names(pars)))
      
      reporting_prim_pars_1 <- if(primary_fitted){pars[reporting_prim_vec_1]}else{
        true_values[grepl('primary_care_rate', names(true_values))]
      }
      reporting_sec_pars_1 <- if(secondary_fitted){pars[reporting_sec_vec_1]}else{
        true_values[grepl('secondary_care_rate', names(true_values))]
      }
    }
    reporting_pars_1 <- c(reporting_prim_pars_1, reporting_sec_pars_1)
    
    imd_reporting_pars <- if(imd_splines_fitted){
      pars[grepl('imd_spline', names(pars))]}else{
        true_values[grepl('imd_spline', names(true_values))]
      }
    
    if(
      
      ## TRANSMISSIBILITY
      trans_1 < min_trans || trans_1 > max_trans ||
      
      ## SUSCEPTIBILITY
      sum(susceptibility_vec_1 < min_susc) > 0 || sum(susceptibility_vec_1 > max_susc) > 0 ||
      
      ## INITIAL INFECTED
      init_1 < min_log_init_inf || init_1 > max_log_init_inf ||
      
      ## REPORTING
      any(reporting_pars_1 < min_reporting) || any(reporting_pars_1 > max_reporting) ||
      
      ## IMD-SPECIFIC REPORTING
      any(reporting_pars_1*exp(max(imd_reporting_pars)) > max_reporting) ||
      
      R0_1 < min_r0 || R0_1 > max_r0 
      
    ) {return(-Inf)}
    
    ## SECOND SUBTYPE
    if(n_subtypes == 2){
      
      susceptibility_vec_2 <- unname(if(susc_fitted){fcn_assign_ages(
        pars['children_susceptibility_epid_2'],
        pars['adults_susceptibility_epid_2'],
        pars['older_adults_susceptibility_epid_2'],
        age_labels
      )}else{fcn_assign_ages(
        true_values['children_susceptibility_epid_2'],
        true_values['adults_susceptibility_epid_2'],
        true_values['older_adults_susceptibility_epid_2'],
        age_labels
      )})
      
      trans_2 <- ifelse(trans_fitted, pars['transmissibility_epid_2'], true_values['transmissibility_epid_2'])
      
      init_2 <- ifelse(init_fitted, pars['init_infected_epid_2'], true_values['init_infected_epid_2'])
      
      R0_2 <- R0_func(susceptibility = susceptibility_vec_2,
                      inf_period = epid_periods[2],
                      beta_in = trans_2,
                      cm_in = cm_input,
                      per_capita = T,
                      population_vector = demography_input$population)
      
      if(subtype_spec_rates){
        reporting_prim_vec_2 <- which(grepl('primary_care_rate', names(pars)) & grepl('epid_2', names(pars)))
        reporting_sec_vec_2 <- which(grepl('secondary_care_rate', names(pars)) & grepl('epid_2', names(pars)))
        
        reporting_prim_pars_2 <- if(primary_fitted){pars[reporting_prim_vec_2]}else{
          true_values[grepl('primary_care_rate', names(true_values)) & grepl('epid_2', names(true_values))]
        }
        reporting_sec_pars_2 <- if(secondary_fitted){pars[reporting_sec_vec_2]}else{
          true_values[grepl('secondary_care_rate', names(true_values)) & grepl('epid_2', names(true_values))]
        }
        reporting_pars_2 <- c(reporting_prim_pars_2, reporting_sec_pars_2)
      }
      
      if(
        
        ## TRANSMISSIBILITY
        trans_2 < min_trans || trans_2 > max_trans ||
        
        ## SUSCEPTIBILITY
        sum(susceptibility_vec_2 < min_susc) > 0 || sum(susceptibility_vec_2 > max_susc) > 0 ||
        
        ## INITIAL INFECTED
        init_2 < min_log_init_inf || init_2 > max_log_init_inf ||
        
        R0_2 < min_r0 || R0_2 > max_r0 
        
      ) {return(-Inf)}
      
      if(subtype_spec_rates){if(
        ## REPORTING
        any(reporting_pars_2 < min_reporting) || any(reporting_pars_2 > max_reporting) ||
        
        ## IMD-SPECIFIC REPORTING
        any(reporting_pars_2*exp(max(imd_reporting_pars)) > max_reporting)
        ) {return(-Inf)}}
        
    }
    
    ## IMD SPLINES
    if(any(imd_reporting_pars < min_spline) || any(imd_reporting_pars > max_spline)){return(-Inf)}
    
    lprob <- 0
    
    if(susc_fitted | trans_fitted){
      # Scaled normal prior on R0 (pnorm(min_r0) is the log normalising constant)
      lprob <- lprob + dnorm(R0_1, mean = r0_mean, sd = r0_sd, log = TRUE) -
        pnorm(min_r0, mean = r0_mean, sd = r0_sd, lower.tail = FALSE, log.p = TRUE)
    }
    if(trans_fitted){
      # Uniform prior on transmissibility 
      lprob <- lprob + dunif(trans_1, min = min_trans, max = max_trans, log = TRUE)
      
    }
    if(susc_fitted){
      # Beta prior on susceptibility
      lprob <- lprob + sum(dbeta(susceptibility_vec_1, shape1 = shape1_susc, shape2 = shape2_susc, log = TRUE))
    }
    if(init_fitted){
      # Uniform prior on initial infected
      lprob <- lprob + dunif(init_1, min = min_log_init_inf, max = max_log_init_inf, log = TRUE)
    }
    if(primary_fitted){
      # Beta prior on primary care reporting rates
      lprob <- lprob + sum(dbeta(reporting_prim_pars_1, 
                                 shape1 = prim_beta['a'], 
                                 shape2 = prim_beta['b'], log = TRUE))
    }
    if(secondary_fitted){
      # Beta prior on secondary care reporting rates
      lprob <- lprob + sum(dbeta(reporting_sec_pars_1, 
                                 shape1 = sec_beta['a'], 
                                 shape2 = sec_beta['b'], log = TRUE))
    }
    
    if(n_subtypes == 2){
      
      # priors on second set of epi parameters
      if(susc_fitted | trans_fitted){
        # Scaled normal prior on R0
        lprob <- lprob + dnorm(R0_2, mean = r0_mean, sd = r0_sd, log = TRUE) -
          pnorm(min_r0, mean = r0_mean, sd = r0_sd, lower.tail = FALSE, log.p = TRUE)
      }
      if(trans_fitted){
        # Uniform prior on transmissibility 
        lprob <- lprob + dunif(trans_2, min = min_trans, max = max_trans, log = TRUE)
        
      }
      if(susc_fitted){
        # Beta prior on susceptibility
        lprob <- lprob + sum(dbeta(susceptibility_vec_2, shape1 = shape1_susc, shape2 = shape2_susc, log = TRUE))
      }
      if(init_fitted){
        # Uniform prior on initial infected
        lprob <- lprob + dunif(init_2, min = min_log_init_inf, max = max_log_init_inf, log = TRUE)
      }
      if(primary_fitted & subtype_spec_rates){
        # Beta prior on primary care reporting rates
        lprob <- lprob + sum(dbeta(reporting_prim_pars_2, 
                                   shape1 = prim_beta['a'], 
                                   shape2 = prim_beta['b'], log = TRUE))
      }
      if(secondary_fitted & subtype_spec_rates){
        # Beta prior on secondary care reporting rates
        lprob <- lprob + sum(dbeta(reporting_sec_pars_2, 
                                   shape1 = sec_beta['a'], 
                                   shape2 = sec_beta['b'], log = TRUE))
      }
      
    }
    
    # Normal prior on spline parameters
    lprob <- lprob + sum(dnorm(imd_reporting_pars, mean = imd_mean, sd = imd_sd, log = TRUE))
    
    lprob <- unname(lprob)
    
    return(lprob)
  }
  
  # get beta parameters from mean and concentration
  beta_pars <- function(mean, concentration) {
    c(a = mean * concentration, b = (1 - mean) * concentration)
  }
  
  # set up priors and lower/upper bounds
  {
  # IGPR and IHR centred roughly around the crude estimates (based on attack rate etc.)
  beta_constrainer <- 200
  prim_beta  <- if(primary_fitted){
    beta_pars(initial_parameters[which(grepl('primary_care',names(parameters_to_fit)[parameters_to_fit]))[1]], beta_constrainer)
    }else{
      beta_pars(true_values[which(grepl('primary_care',names(true_values)))[1]], beta_constrainer)
  }
  sec_beta   <- if(secondary_fitted){
    beta_pars(initial_parameters[which(grepl('secondary_care',names(parameters_to_fit)[parameters_to_fit]))[1]], beta_constrainer)
  }else{
    beta_pars(true_values[which(grepl('secondary_care',names(true_values)))[1]], beta_constrainer)
  }
  
  # Susceptibility beta distributed, mean at 0.5
  shape1_susc <- 2
  shape2_susc <- 2
  # R0 centred at 2 
  r0_mean <- 2
  r0_sd   <- 0.4
  # IMD splines normal around 0
  imd_mean <- 0
  imd_sd <- 0.5
  
  ## set bounds
  min_trans <- 0; max_trans <- 1
  min_susc <- 0; max_susc <- 1
  min_r0 <- 1; max_r0 <- 4
  min_log_init_inf <- 0; max_log_init_inf <- 4
  min_reporting <- 0; max_reporting <- 1
  min_spline <- -log(5); max_spline <- log(5) # equivalent to IMD ratios at most
  # 5x higher/lower than each other in IMD 1 vs 3 or IMD 5 vs 3,
  # which would lead to huge ratios between IMD 1 and IMD 5 at the extremes
  
  n_report_per_subtype <- N_IGPR_VARS + N_IHR_VARS
  
  ## set up sampler 
  lower_vals <- if(subtype_spec_rates){ 
    c(rep(c(min_trans, rep(min_susc, 3), min_log_init_inf,
          rep(min_reporting, n_report_per_subtype)), n_subtypes),
    rep(min_spline, 4))
    }else{
      c(rep(c(min_trans, rep(min_susc, 3), min_log_init_inf), n_subtypes),
        rep(min_reporting, n_report_per_subtype),
        rep(min_spline, 4))
    }
  upper_vals <- if(subtype_spec_rates){ 
    c(rep(c(max_trans, rep(max_susc, 3), max_log_init_inf,
            rep(max_reporting, n_report_per_subtype)), n_subtypes),
      rep(max_spline, 4))
    }else{
        c(rep(c(max_trans, rep(max_susc, 3), max_log_init_inf), n_subtypes),
          rep(max_reporting, n_report_per_subtype),
          rep(max_spline, 4))
    }
  }
  
  # keep only the parameters being fitted
  lower_vals <- lower_vals[parameters_to_fit]
  upper_vals <- upper_vals[parameters_to_fit]
  
  sampler <- function(n = 1){
    ncol_out <- if(is.null(ncol(initial_parameters))){
      length(initial_parameters)
      }else{
      ncol(initial_parameters)
    }
    out <- matrix(NA, nrow = n, ncol = ncol_out)
    for(j in 1:n){
      repeat {
      valid <- FALSE
      while(!valid){
        repeat {
          R0_1 <- rnorm(1, mean = r0_mean, sd = r0_sd)
          if (R0_1 >= min_r0 && R0_1 <= max_r0) break
        }
        if(n_subtypes == 2){
          repeat {
            R0_2 <- rnorm(1, mean = r0_mean, sd = r0_sd)
            if (R0_2 >= min_r0 && R0_2 <= max_r0) break
          }
        }
        
        if(susc_fitted){
          susc_1 <- rbeta(3, shape1_susc, shape2_susc)  
        }else{susc_1 <- true_values[grepl('susceptibility_epid_1', names(true_values))]}
        
        if(trans_fitted){
        trans_1 <- R0_func(
          susceptibility    = fcn_assign_ages(susc_1[1],
                                              susc_1[2],
                                              susc_1[3], 
                                              age_labels),
          inf_period        = epid_periods[2],
          beta_in           = 1,
          cm_in             = cm_input,
          per_capita        = TRUE,
          population_vector = demography_input$population,
          R0assumed         = R0_1,
          return_beta       = TRUE
        )
        }else{trans_1 <- true_values['transmissibility_epid_1']}
        
        if(n_subtypes == 2){
          
          if(susc_fitted){
            susc_2 <- rbeta(3, shape1_susc, shape2_susc)
          }else{susc_2 <- true_values[grepl('susceptibility_epid_2', names(true_values))]}
          
          if(trans_fitted){
          trans_2 <- R0_func(
            susceptibility    = fcn_assign_ages(susc_2[1],
                                                susc_2[2],
                                                susc_2[3],  
                                                age_labels),
            inf_period        = epid_periods[2],
            beta_in           = 1,
            cm_in             = cm_input,
            per_capita        = TRUE,
            population_vector = demography_input$population,
            R0assumed         = R0_2,
            return_beta       = TRUE
          )
          }else{trans_2 <- true_values['transmissibility_epid_2']}
        }
        
        R0_chk_1 <- R0_func(susceptibility = fcn_assign_ages(susc_1[1], susc_1[2], susc_1[3], age_labels),
                            inf_period = epid_periods[2], beta_in = trans_1, cm_in = cm_input,
                            per_capita = TRUE, population_vector = demography_input$population)
        valid <- trans_1 >= min_trans && trans_1 <= max_trans &&
          R0_chk_1 >= min_r0 && R0_chk_1 <= max_r0
        
        if(n_subtypes == 2){
          R0_chk_2 <- R0_func(susceptibility = fcn_assign_ages(susc_2[1], susc_2[2], susc_2[3], age_labels),
                              inf_period = epid_periods[2], beta_in = trans_2, cm_in = cm_input,
                              per_capita = TRUE, population_vector = demography_input$population)
          valid <- valid && trans_2 >= min_trans && trans_2 <= max_trans &&
            R0_chk_2 >= min_r0 && R0_chk_2 <= max_r0
        }
        
      }
      
      # Check trans is within bounds
      if(trans_1 < min_trans | trans_1 > max_trans) next
      
      if(n_subtypes == 2){
        if(trans_2 < min_trans | trans_2 > max_trans) next
      }
      
      init_1 <- if(init_fitted){
        runif(1, min_log_init_inf, max_log_init_inf)
      }else{true_values['init_infected_epid_1']}
      
      ## IMD splines normal around 0, SD = 0.5
      if(imd_splines_fitted){
        imd_spline_samples <- rnorm(4, mean = imd_mean, sd = imd_sd)  
      }else{imd_spline_samples <- true_values[grepl('imd_spline', names(true_values))]}
      
      # Check IMD splines are within bounds
      if(sum(imd_spline_samples < min_spline) + 
         sum(imd_spline_samples > max_spline) > 0) next
      
      # Draw reporting rates from Beta priors
      if(primary_fitted){
        prim_rates_1 <- rbeta(N_IGPR_VARS, shape1 = prim_beta['a'], shape2 = prim_beta['b'])
      }else{prim_rates_1 <- true_values[grepl('primary_care', names(true_values)) &
                                          grepl('epid_1', names(true_values))]}
      if(secondary_fitted){
        sec_rates_1  <- rbeta(N_IHR_VARS, shape1 = sec_beta['a'],  shape2 = sec_beta['b'])
      }else{sec_rates_1 <- true_values[grepl('secondary_care', names(true_values)) &
                                         grepl('epid_1', names(true_values))]}
      
      # check imd-specific reporting rates 
      if(any(c(prim_rates_1, sec_rates_1)*exp(max(imd_spline_samples)) > max_reporting)) next
      
      if(n_subtypes == 2){
        
        init_2 <- if(init_fitted){
          runif(1, min_log_init_inf, max_log_init_inf)
        }else{true_values['init_infected_epid_2']}
        
        if(subtype_spec_rates){
          # Draw reporting rates from Beta priors
          if(primary_fitted){
            prim_rates_2 <- rbeta(N_IGPR_VARS, shape1 = prim_beta['a'], shape2 = prim_beta['b'])
          }else{prim_rates_2 <- true_values[grepl('primary_care', names(true_values)) &
                                              grepl('epid_2', names(true_values))]}
          if(secondary_fitted){
            sec_rates_2 <- rbeta(N_IHR_VARS, shape1 = sec_beta['a'],  shape2 = sec_beta['b'])
          }else{sec_rates_2 <- true_values[grepl('secondary_care', names(true_values)) &
                                             grepl('epid_2', names(true_values))]}
          
          # check imd-specific reporting rates 
          if(any(c(prim_rates_2, sec_rates_2)*exp(max(imd_spline_samples)) > max_reporting)) next
        }
        
      }
      
      out_vec <- if(n_subtypes == 2){
        
        if(subtype_spec_rates){
          c(
            trans_1, susc_1,
            init_1,  # log init infected, uniform
            prim_rates_1,                                     # primary care rates
            sec_rates_1,                                      # secondary care rates
            trans_2, susc_2,
            init_2,  # log init infected, uniform
            prim_rates_2,                                     # primary care rates
            sec_rates_2,                                      # secondary care rates
            imd_spline_samples       # IMD spline, normal around 0
          )
        }else{
          c(
            trans_1, susc_1,
            init_1,  # log init infected, uniform
            trans_2, susc_2,
            init_2,  # log init infected, uniform
            prim_rates_1,                                     # primary care rates
            sec_rates_1,                                      # secondary care rates
            imd_spline_samples       # IMD spline, normal around 0
          )
        }
        
        }else{
          
          c(
            trans_1, susc_1,
            init_1,  # log init infected, uniform
            prim_rates_1,                                     # primary care rates
            sec_rates_1,                                  # secondary care rates
            imd_spline_samples       # IMD spline, normal around 0
          )
          
        }
      
      out_vec <- out_vec[parameters_to_fit] # only keep the parameters being fitted anyway
      
      out[j, ] <- out_vec
      
      break
      }
    }
    return(out)
  }
  
  ## prior
  prior <- createPrior(density = llprior, 
                       sampler = sampler,
                       lower = lower_vals,
                       upper = upper_vals)
  
  bayesianSetup <- createBayesianSetup(
    likelihood = llikelihood, 
    prior = prior,
    parallel = "external"
  )
  
  settings <- list(
    iterations = (nburn + n_samples*thinning) * n_pop_internal,
    burnin = 0,
    thin = 1,
    message = F,
    nrChains = n_chains,
    startValue = prior$sampler(n_pop_internal) #initial_parameters
  )
  
  if(return_pars_llikelihood){
    return(data.table(llikelihood = llikelihood(initial_parameters), 
                      llprior = llprior(initial_parameters),
                      llposterior = llikelihood(initial_parameters) + llprior(initial_parameters)))
  }
  
  out <- runMCMC(bayesianSetup = bayesianSetup, sampler = 'DEzs', settings = settings)
  
  samp <- getSample(out, start = nburn + 1, thin = thinning, coda = TRUE)
  
  nPar <- out$setup$numPars
  
  lookupComponents <- function(chainMat, cache, nPar) {
    parMat <- chainMat[, 1:nPar, drop = FALSE]
    comp <- t(apply(parMat, 1, function(par) {
      val <- mget(make_key(par), envir = cache, ifnotfound = list(c(NA_real_, NA_real_, NA_real_)))[[1]]
      val
    }))
    colnames(comp) <- c("LL1", "LL2","LL3")
    coda::mcmc(cbind(chainMat, comp))
  }
  
  LLcomponents <- if (coda::is.mcmc.list(out$chain)) {
    coda::as.mcmc.list(lapply(out$chain, lookupComponents, cache = LLcache, nPar = nPar))
  } else {
    lookupComponents(out$chain, LLcache, nPar)
  }
  
  for(sample in 1:length(samp)){
    
    samp[[sample]] <- cbind(samp[[sample]], 
                            LLcomponents[[sample]][nburn + thinning*(0:(n_samples-1)) + 1, c('LP','LL','LPr','LL1','LL2','LL3')])
    
  }
  
  if(save_all){
    
    return(out)
    
  }else{
    
    return(samp)
    
  }
  
}

## FUNCTION TO MAKE PRIORS ##

make_priors <- function(){
  
  parameters_to_fit_fcn <- parameters_to_fit
  parameters_to_fit_fcn <- c(parameters_to_fit_fcn,T)
  names(parameters_to_fit_fcn)[length(parameters_to_fit_fcn)] <- 'Reff'
  
  # which parameters are being fitted? 
  trans_fitted <- parameters_to_fit_fcn['transmissibility_epid_1']
  susc_fitted <- parameters_to_fit_fcn['children_susceptibility_epid_1']
  init_fitted <- parameters_to_fit_fcn['init_infected_epid_1']
  primary_fitted <- parameters_to_fit_fcn['primary_care_rate_children_low_epid_1']
  secondary_fitted <- parameters_to_fit_fcn['secondary_care_rate_children_low_epid_1']
  imd_splines_fitted <- parameters_to_fit_fcn['imd_spline_primary_1']
  
  RISK_RATIOS_FIXED <- !any(grepl('_high', names(parameters_to_fit_fcn)))
  N_IGPR_VARS <- N_IHR_VARS <- ifelse(RISK_RATIOS_FIXED, 3, 6)
  
  # get beta parameters from mean and concentration
  beta_pars <- function(mean, concentration) {
    c(a = mean * concentration, b = (1 - mean) * concentration)
  }
  
  for(season in est_health_ratios$index){
    
    # set up priors and lower/upper bounds
    {
      # IGPR and IHR centred roughly around the crude estimates (based on attack rate etc.)
      beta_constrainer <- 200
      prim_beta  <- beta_pars(
        (est_health_ratios %>% filter(index == season))$prim,
        beta_constrainer)
      sec_beta   <- beta_pars(
        (est_health_ratios %>% filter(index == season))$sec,
        beta_constrainer)
      
      # Susceptibility beta distributed, mean at 0.5
      shape1_susc <- 2
      shape2_susc <- 2
      # R0 centred at 2 
      r0_mean <- 2
      r0_sd   <- 0.4
      # IMD splines normal around 0
      imd_mean <- 0
      imd_sd <- 0.5
      
      ## set bounds
      min_trans <- 0; max_trans <- 1
      min_susc <- 0; max_susc <- 1
      min_r0 <- 1; max_r0 <- 4
      min_log_init_inf <- 0; max_log_init_inf <- 4
      min_reporting <- 0; max_reporting <- 1
      min_spline <- -log(5); max_spline <- log(5) # equivalent to IMD ratios at most
      # 5x higher/lower than each other in IMD 1 vs 3 or IMD 5 vs 3,
      # which would lead to huge ratios between IMD 1 and IMD 5 at the extremes
      
      n_report_per_subtype <- N_IGPR_VARS + N_IHR_VARS
      
      ## set up sampler
      lower_vals <- c(
        c(min_trans, rep(min_susc, 3), min_log_init_inf,
          rep(min_reporting, n_report_per_subtype)),
        rep(min_spline, 4), min_r0
      )
      upper_vals <- c(
        c(max_trans, rep(max_susc, 3), max_log_init_inf,
          rep(max_reporting, n_report_per_subtype)),
        rep(max_spline, 4), max_r0
      )
    }
    
    ## keep only the parameters being fitted
    # lower_vals <- lower_vals[parameters_to_fit_fcn]
    # upper_vals <- upper_vals[parameters_to_fit_fcn]
    
    n_increment <- 1000
    
    values_in <- data.table(
      variable = rep(names(parameters_to_fit_fcn), each = n_increment),
      increment = rep(1:n_increment, length(names(parameters_to_fit_fcn))),
      x = 0,
      y = 0
    )
    
    for(k in 1:length(parameters_to_fit_fcn)){
      
      x_var <- seq(lower_vals[k],
                   upper_vals[k],
                   length = n_increment)
      
      if(grepl('susceptibility',names(parameters_to_fit_fcn)[k])){
        y_var <- dbeta(x_var, shape1 = shape1_susc, shape2 = shape2_susc)
      }
      if(grepl('Reff',names(parameters_to_fit_fcn)[k])){
        y_var <- dnorm(x_var, mean = r0_mean, sd = r0_sd)/
          pnorm(min_r0, mean = r0_mean, sd = r0_sd, lower.tail = FALSE)
      }
      if(grepl('transmissibility',names(parameters_to_fit_fcn)[k])){
        y_var <- 0 # For now leaving as 0 as the prior is on Reff
      }
      if(grepl('init_inf',names(parameters_to_fit_fcn)[k])){
        y_var <- dunif(x_var, min = min_log_init_inf, max = max_log_init_inf)
      }
      if(grepl('primary_care',names(parameters_to_fit_fcn)[k])){
        y_var <- dbeta(x_var, shape1 = prim_beta['a'], shape2 = prim_beta['b'])
      }
      if(grepl('secondary_care',names(parameters_to_fit_fcn)[k])){
        y_var <- dbeta(x_var, shape1 = sec_beta['a'], shape2 = sec_beta['b'])
      }
      if(grepl('imd_spline',names(parameters_to_fit_fcn)[k])){
        y_var <- dnorm(x_var, mean = imd_mean, sd = imd_sd)
      }
      
      values_in[variable == names(parameters_to_fit_fcn)[k],
                x := x_var]
      
      values_in[variable == names(parameters_to_fit_fcn)[k],
                y := y_var]
      
    }
    
    values_in[, index := season]
    
    values_in_all_seasons <- if(season == est_health_ratios$index[1]){
      copy(values_in)
    }else{
      rbind(values_in_all_seasons,
            values_in)
    }
                                
    
  }
  
  return(values_in_all_seasons)
  
}

## FUNCTIONS TO PLOT MCMC SAMPLES ##

plot_trace <- function(var, filtered = F){
  
  data <- if(filtered){mcmc_samples_filtered_burned}else{mcmc_samples_filtered} 
  
  if(var %notin% c('logposterior','loglikelihood','logprior')){
    data <- data %>% select(! c(logposterior,loglikelihood,logprior))
  }
  
  var_label <- gsub('_rate_','_rate\n', var)
  var_label <- gsub('_spline_','_spline\n', var_label)
  
  var_label <- if(var=='Reff'){'\nReff (calculated after)'}else{
    if(var=='init_infected'){'Initial infected (log10)'}else{var_label}
  }
  if(var=='logposterior'){var_label <- 'Log-likelihood'}
  
  use_colors <- n_distinct(data$job) <= 10
  
  epid_pars_joining <- epid_pars %>% 
    mutate(true_value = value) %>% 
    filter(name == var) %>% 
    select(epidemic, epidemic_of_season, season, subtype, name, true_value)
  
  if(!(var %in% colnames(data))){
    
    var_column <- colnames(data)[substr(colnames(data), 1, nchar(colnames(data)) - 7) == var]
    
    range_data <- c(unlist(c(data %>% select(contains(var)))), (priors_d %>% 
                                         select(!index) %>% unique() %>% 
                                         filter(variable == var, y > 1e-20))$x)
    ylim_vec <- c(min(range_data), max(range_data))
      
    p <- data %>%
      select(iteration, epidemic, chain, job, !!!syms(var_column)) %>% 
      pivot_longer(!c(iteration,epidemic,chain, job)) %>% drop_na() %>% 
      mutate(epidemic_of_season = as.numeric(substr(name, nchar(name), nchar(name))),
             name = substr(name, 1, nchar(name) - 7)) %>% 
      left_join(epid_pars_joining, by = c('epidemic','epidemic_of_season','name')) %>% 
      filter(!is.na(season)) %>% # remove non-real epidemics
      mutate(true_value_NA = case_when(is.na(true_value) ~ T, 
                                       T ~ F)) %>% 
      mutate(true_value = case_when(is.na(true_value) ~ 0, T ~ true_value)) %>% 
      mutate(epidemic = paste0("Season ", epidemic),
             subtype_season = paste0(season, ": ", subtype)) %>% 
      ggplot() +
      geom_hline(aes(yintercept = true_value, alpha = true_value_NA), lty=2) +
      scale_alpha_manual(values = c(1,0)) + ylim(ylim_vec) + 
      facet_grid(.~subtype_season) +
      theme_lg() + labs(y = var_label) +
      theme(legend.position = 'none') + labs(x = 'Iteration (1000s)')
    
    # remove seasons unless plotting IGPR/IHR
    if(grepl('_rate_', var)){
      
      prior_plot <- priors_d %>% 
        filter(variable == var) %>% mutate(facet='prior') %>% 
        ggplot() +
        geom_area(aes(x = x, y = y, fill = as.factor(index), 
                      group = index),
                  alpha = 0.8) +
        theme_lg() + coord_flip() + labs(x='',y='') +
        scale_fill_manual(values = c('#993955','#AE76A6','#A3C3D9')) +
        scale_color_manual(values = c('#993955','#AE76A6','#A3C3D9')) +
        facet_grid(.~facet) + ylim(ylim_vec) +
        theme(axis.title=element_blank(),
              axis.text=element_blank(),
              axis.ticks.x=element_blank(),
              axis.ticks.y=element_blank()) + 
        theme(legend.position = 'none')
      
    }else{
      
      prior_plot <- priors_d %>% 
        select(!index) %>% unique() %>% 
        filter(variable == var) %>% mutate(facet='prior') %>% 
        ggplot() +
        geom_area(aes(x = x, y = y),
                  fill = '#FFADC6') +
        theme_lg() + coord_flip() + labs(x='',y='') +
        facet_grid(.~facet) + ylim(ylim_vec) +
        theme(axis.title=element_blank(),
              axis.text=element_blank(),
              axis.ticks.x=element_blank(),
              axis.ticks.y=element_blank())
        }
    
  }else{
    
    if(var == 'logposterior'){
      
      epid_pars_joining <- epid_pars %>% 
        select(epidemic, season) %>% unique()
      
      p <- data %>% select(iteration, epidemic, chain, job,
                           logposterior) %>%
        pivot_longer(!c(iteration,epidemic,chain,job)) %>%
        left_join(epid_pars_joining, by = c('epidemic')) %>% 
        filter(!is.na(season)) %>% # remove non-real epidemics
        mutate(epidemic = paste0("Season ", epidemic)) %>% 
        ggplot() +
        # geom_hline(yintercept = 0, lty=2) +
        facet_grid(.~season, scales = 'free') +
        theme_lg() + labs(y = var_label) + 
        theme(legend.position = 'none') + labs(x = 'Iteration (1000s)')
      
      p_filt <- data %>% select(iteration, epidemic, chain, job,
                                logposterior) %>%
        pivot_longer(!c(iteration,epidemic,chain,job)) %>%
        left_join(epid_pars_joining, by = c('epidemic')) %>% 
        filter(!is.na(season)) %>% # remove non-real epidemics
        left_join(true_log_likelihood, by = 'epidemic') %>% 
        mutate(epidemic = paste0("Season ", epidemic)) %>% 
        filter(iteration > 0.3*max(iteration)) %>% 
        ggplot() +
        geom_hline(aes(yintercept = llposterior), lty=2) +
        # geom_label(data = data %>% left_join(true_log_likelihood, by = 'epidemic') %>% 
        #              select(iteration, true_log_likelihood) %>% filter(iteration == max(iteration)) %>% 
        #              unique(),
        #              aes(x = iteration/1000, y = true_log_likelihood),
        #            label = 'log-likelihood of\ntrue parameters', hjust=1) +
        facet_wrap(.~season, scales = 'free', nrow = 1) +
        theme_lg() + labs(y = var_label) + 
        theme(legend.position = 'none') + labs(x = 'Iteration (1000s)')
      
      ref <- which.max(data$gp_likelihood + data$hospital_likelihood + 
                         data$subtype_likelihood +
                         data$logprior)
      
      delta <- cbind(iteration = data$iteration, 
                     epidemic = data$epidemic, 
                     chain = data$chain,
                     GP    = data$gp_likelihood     - data$gp_likelihood[ref],
                     H     = data$hospital_likelihood      - data$hospital_likelihood[ref],
                     SUB = data$subtype_likelihood,
                     prior = data$logprior - data$logprior[ref])
      delta <- data.frame(delta)
      
      p2 <- data %>% select(iteration, epidemic, chain,
                            logposterior, logprior, gp_likelihood, hospital_likelihood,
                      subtype_likelihood) %>%
        pivot_longer(!c(iteration,epidemic,chain,logposterior)) %>%
        left_join(epid_pars_joining, by = c('epidemic')) %>% 
        filter(!is.na(season)) %>% # remove non-real epidemics
        mutate(epidemic = paste0("Season ", epidemic)) %>% 
        group_by(iteration, epidemic, season, logposterior, name) %>% 
        summarise(value = mean(value, na.rm = T),
                  logposterior = mean(logposterior, na.rm = T)) %>% 
        filter(value != -Inf) %>% 
        # mutate(value = value/logposterior) %>% 
        mutate(name = gsub('_',' ', name)) %>% 
        group_by(iteration, epidemic, season) %>% mutate(tot_value = sum(value)) %>% 
        ggplot() +
        geom_bar(aes(iteration/1000, y = value/tot_value, fill = name),
                 position = 'stack', stat = 'identity', width = 0.5) +
        # geom_line(aes(iteration/1000, y = -value/min(value), 
                      # group = name, lty = name)) +
        scale_fill_manual(values = c('#157145','#57A773','#1C2541','#9BD1E5')) +
        facet_grid(.~season, scales = 'free') +
        theme_minimal() + labs(y = 'Proportion of log-likelihood', fill = '') + 
        scale_x_continuous(expand = expansion(c(0,0))) + 
        scale_y_continuous(expand = expansion(c(0,0))) + 
        # scale_linetype_manual(values = c(2,3,1)) + 
        theme(legend.position = 'bottom') +
        labs(x = 'Iteration (1000s)')
      
      # p2 <- data %>% select(iteration, epidemic, chain,
      #                             logprior, gp_likelihood, hospital_likelihood,
      #                             subtype_likelihood) %>% #delta %>% 
      #   pivot_longer(!c(iteration,epidemic,chain)) %>%
      #   left_join(epid_pars_joining, by = c('epidemic')) %>% 
      #   filter(!is.na(season)) %>% # remove non-real epidemics
      #   mutate(epidemic = paste0("Season ", epidemic)) %>% 
      #   group_by(iteration, epidemic, season, name) %>% 
      #   summarise(value = mean(value, na.rm = T)) %>% 
      #   filter(value != -Inf) %>% 
      #   mutate(name = gsub('_',' ', name)) %>% 
      #   group_by(iteration, epidemic, season) %>% mutate(tot_value = sum(value)) %>% 
      #   filter(iteration > 20000) %>% 
      #   ggplot() +
      #   # geom_bar(aes(iteration/1000, y = value/tot_value, fill = name),
      #   #          position = 'fill', stat = 'identity', width = 0.5) +
      #   geom_line(aes(iteration/1000, y = value, group = name, col = name),
      #             lwd = 0.8) +
      #   scale_color_manual(values = c('#157145','#57A773','#1C2541','#9BD1E5')) +
      #   facet_grid(.~season, scales = 'free') +
      #   theme_minimal() + labs(y = 'Proportion of log-likelihood', col = '') + 
      #   scale_x_continuous(expand = expansion(c(0,0))) + 
      #   scale_y_continuous(expand = expansion(c(0,0))) + 
      #   # scale_linetype_manual(values = c(2,3,1)) + 
      #   theme(legend.position = 'bottom') +
      #   labs(x = 'Iteration (1000s)'); suppressWarnings(print(p2))
      
    }else{
      
      epid_pars_joining <- epid_pars_joining %>% 
        select(!c(subtype, epidemic_of_season)) %>% unique()
      
      range_data <- c(data[, get(var)], (priors_d %>% 
                        select(!index) %>% unique() %>% 
                        filter(variable == var, y > 1e-20))$x)
      
      p <- data %>% select(iteration, epidemic, chain, job, !!!syms(var)) %>%
        pivot_longer(!c(iteration,epidemic,chain, job)) %>%
        left_join(epid_pars_joining, by = c('epidemic','name')) %>% 
        filter(!is.na(season)) %>% # remove non-real epidemics
        mutate(true_value_NA = case_when(is.na(true_value) ~ T, 
                                         T ~ F)) %>% 
        mutate(true_value = case_when(is.na(true_value) ~ 0, T ~ true_value)) %>% 
        mutate(epidemic = paste0("Season ", epidemic)) %>% 
        ggplot() +
        geom_hline(aes(yintercept = true_value, alpha = true_value_NA), lty=2) +
        scale_alpha_manual(values = c(1,0)) +
        facet_grid(.~season) +
        theme_lg() + labs(y = var_label) +
        ylim(c(min(range_data), max(range_data))) + 
        theme(legend.position = 'none') + labs(x = 'Iteration (1000s)')
      
      # remove seasons unless plotting IGPR/IHR
      if(grepl('_rate_', var)){
        
        prior_plot <- priors_d %>% 
          filter(variable == var) %>% mutate(facet='prior') %>% 
          ggplot() +
          geom_area(aes(x = x, y = y, fill = as.factor(index), 
                        group = index),
                    alpha = 0.8) +
          theme_lg() + coord_flip() + labs(x='',y='') +
          scale_fill_manual(values = c('#993955','#AE76A6','#A3C3D9')) +
          scale_color_manual(values = c('#993955','#AE76A6','#A3C3D9')) +
          facet_grid(.~facet) + 
          xlim(c(min(range_data), max(range_data))) + 
          theme(axis.title=element_blank(),
                axis.text=element_blank(),
                axis.ticks.x=element_blank(),
                axis.ticks.y=element_blank()) + 
          theme(legend.position = 'none')
        
      }else{
        
        prior_plot <- priors_d %>% 
          select(!index) %>% unique() %>% 
          filter(variable == var) %>% mutate(facet='prior') %>% 
          ggplot() +
          geom_area(aes(x = x, y = y),
                    fill = '#FFADC6') +
          theme_lg() + coord_flip() + labs(x='',y='') +
          facet_grid(.~facet) +
          xlim(c(min(range_data), max(range_data))) + 
          theme(axis.title=element_blank(),
                axis.text=element_blank(),
                axis.ticks.x=element_blank(),
                axis.ticks.y=element_blank())
      }
      
    }
    
  }
  
  if(var=='init_infected'){
    p <- p + scale_y_log10()
  }
  
  if(use_colors){
    
    p <- p +
      geom_line(aes(x = iteration/1000, y = value, col = as.factor(job), group = chain),
                alpha = 0.4)
      
  }else{
    
    p <- p +
      geom_line(aes(x = iteration/1000, y = value, group = chain), alpha = 0.2)
    
  }
  
  if(var == 'logposterior'){
    
    p_filt <- p_filt +
      geom_line(aes(x = iteration/1000, y = value, col = as.factor(job), group = chain),
                alpha = 0.4) #+ 
      # geom_label(data = data %>% left_join(true_log_likelihood, by = 'epidemic') %>% 
      #              select(iteration, true_log_likelihood) %>% filter(iteration == max(iteration)) %>% 
      #              unique(),
      #            aes(x = iteration/1000, y = true_log_likelihood),
      #            label = 'log-likelihood of\ntrue parameters', hjust=1)
    
    p_filt + suppressWarnings(print(p2)) + plot_layout(nrow = 2)
    
  }else{
  
    p + prior_plot + plot_layout(nrow = 1, widths = c(6,1))
    
  }
  
}


plot_density <- function(var, filtered = T){
  
  data <- if(filtered){mcmc_samples_filtered_burned}else{mcmc_samples_filtered}
  
  if(var %notin% c('logposterior','loglikelihood','logprior')){
    data <- data %>% select(! c(logposterior,loglikelihood,logprior))
  }
  
  var_label <- gsub('_rate_','_rate\n', var)
  var_label <- gsub('_spline_','_spline\n', var_label)
  
  var_label <- if(var=='Reff'){'\nReff (calculated after)'}else{
    if(var=='init_infected'){'Initial infected (log10)'}else{var_label}
  }
  
  epid_pars_joining <- epid_pars %>% 
    mutate(true_value = value) %>% 
    filter(name == var) %>% 
    select(epidemic, epidemic_of_season, season, subtype, name, true_value)
  
  if(!(var %in% colnames(data))){
    
    var_column <- colnames(data)[substr(colnames(data), 1, nchar(colnames(data)) - 7) == var]
    
    data %>%
      select(iteration, epidemic, chain, !!!syms(var_column)) %>%
      pivot_longer(!c(iteration,epidemic,chain)) %>%
      mutate(epidemic_of_season = as.numeric(substr(name, nchar(name), nchar(name))),
             name = substr(name, 1, nchar(name) - 7)) %>% 
      left_join(epid_pars_joining, by = c('epidemic','epidemic_of_season','name')) %>% 
      filter(!is.na(season)) %>% # remove non-real epidemics
      mutate(true_value_NA = case_when(is.na(true_value) ~ T, 
                                       T ~ F)) %>% 
      mutate(true_value = case_when(is.na(true_value) ~ 0, T ~ true_value)) %>% 
      mutate(epidemic = paste0("Season ", epidemic),
             subtype_season = paste0(season, ": ", subtype)) %>% 
      ggplot() +
      geom_density(aes(x = value, fill = as.factor(chain), group = chain), alpha = 0.4) +
      geom_vline(aes(xintercept = true_value, alpha = true_value_NA), lty=2) +
      scale_alpha_manual(values = c(1,0)) +
      theme_lg() + labs(y = ifelse(var=='R0', 'R0 (calculated after)', var)) +
      facet_grid(.~subtype_season, scales = 'free') +
      theme(legend.position = 'none') +
      labs(y = var_label)
    
  }else{
    
    epid_pars_joining <- epid_pars_joining %>% 
      select(!c(subtype, epidemic_of_season)) %>% unique()
    
    data %>% select(iteration, epidemic, chain, !!!syms(var)) %>%
      pivot_longer(!c(iteration,epidemic,chain)) %>%
      left_join(epid_pars_joining, by = c('epidemic','name')) %>% 
      filter(!is.na(season)) %>% # remove non-real epidemics
      mutate(true_value_NA = case_when(is.na(true_value) ~ T, 
                                       T ~ F)) %>% 
      mutate(true_value = case_when(is.na(true_value) ~ 0, T ~ true_value)) %>% 
      mutate(epidemic = paste0("Season ", epidemic)) %>% 
      ggplot() +
      geom_density(aes(x = value, fill = as.factor(chain), group = chain), alpha = 0.4) +
      geom_vline(aes(xintercept = true_value, alpha = true_value_NA), lty=2) +
      scale_alpha_manual(values = c(1,0)) +
      theme_lg() + labs(y = ifelse(var=='R0', 'R0 (calculated after)', var)) +
      facet_grid(.~season, scales = 'free') +
      theme(legend.position = 'none') +
      labs(y = var_label)
    
  }
  
}


# Second version: merged over jobs/chains and with intervals shown

plot_density_2 <- function(var, filtered = T,
                           interval_width = 0.95){
  
  data <- if(filtered){mcmc_samples_filtered_burned}else{mcmc_samples_filtered}
  
  if(var %notin% c('logposterior','loglikelihood','logprior')){
    data <- data %>% select(! c(logposterior,loglikelihood,logprior))
  }
  
  var_label <- gsub('_rate_','_rate\n', var)
  var_label <- gsub('_spline_','_spline\n', var_label)
  
  var_label <- if(var=='Reff'){'\nReff (calculated after)'}else{
    if(var=='init_infected'){'Initial infected (log10)'}else{var_label}
  }
  
  epid_pars_joining <- epid_pars %>% 
    mutate(true_value = value) %>% 
    filter(name == var) %>% 
    select(epidemic, epidemic_of_season, season, subtype, name, true_value)
  
  height_errorbar <- 100
  
  if(!(var %in% colnames(data))){
    
    var_column <- colnames(data)[substr(colnames(data), 1, nchar(colnames(data)) - 7) == var]
    
    dat <- data %>%
      select(iteration, epidemic, !!!syms(var_column)) %>%
      pivot_longer(!c(iteration,epidemic)) %>%
      mutate(epidemic_of_season = as.numeric(substr(name, nchar(name), nchar(name))),
             name = substr(name, 1, nchar(name) - 7)) %>% 
      left_join(epid_pars_joining, by = c('epidemic','epidemic_of_season','name')) %>% 
      filter(!is.na(season)) %>% # remove non-real epidemics
      mutate(true_value_NA = case_when(is.na(true_value) ~ T, 
                                       T ~ F)) %>% 
      mutate(true_value = case_when(is.na(true_value) ~ 0, T ~ true_value)) %>% 
      mutate(epidemic = paste0("Season ", epidemic),
             subtype_season = paste0(season, ": ", subtype)) %>% 
      group_by(subtype_season) %>% mutate(lower = quantile(value, (1-interval_width)/2),
                                          upper = quantile(value, 1 - (1-interval_width)/2)) %>% 
      mutate(in_interval = ((true_value>=lower)&(true_value<=upper)))
    
    dat %>% 
      ggplot() +
      geom_density(aes(x = value), alpha = 0.4, fill = '#72195A', lwd = 0.8) +
      geom_errorbar(data = dat %>% select(subtype_season, lower, upper) %>% unique(),
                    aes(xmin = lower, xmax = upper, y = height_errorbar), width = 2*height_errorbar, 
                    orientation = "y", lty = 1, lwd = 0.8) + 
      geom_vline(aes(xintercept = true_value, alpha = true_value_NA,
                     col = in_interval), lty=2, lwd = 0.8) +
      scale_alpha_manual(values = c(1,0)) +
      scale_color_manual(values = c('#19323C','#A93F55')) +
      theme_lg() + 
      facet_grid(.~subtype_season, scales = 'free') +
      theme(legend.position = 'none') +
      labs(y = var_label, x = '')
    
  }else{
    
    epid_pars_joining <- epid_pars_joining %>% 
      select(!c(subtype, epidemic_of_season)) %>% unique()
    
    dat <- data %>% select(iteration, epidemic, !!!syms(var)) %>%
      pivot_longer(!c(iteration,epidemic)) %>%
      left_join(epid_pars_joining, by = c('epidemic','name')) %>% 
      filter(!is.na(season)) %>% # remove non-real epidemics
      mutate(true_value_NA = case_when(is.na(true_value) ~ T, 
                                       T ~ F)) %>% 
      mutate(true_value = case_when(is.na(true_value) ~ 0, T ~ true_value)) %>% 
      mutate(epidemic = paste0("Season ", epidemic)) %>% 
      group_by(season) %>% mutate(lower = quantile(value, (1-interval_width)/2),
                                          upper = quantile(value, 1 - (1-interval_width)/2)) %>% 
      mutate(in_interval = ((true_value>=lower)&(true_value<=upper)))
    
    dat %>% 
      ggplot() +
      geom_density(aes(x = value), alpha = 0.4, fill = '#72195A', lwd = 0.8) +
      geom_errorbar(data = dat %>% select(season, lower, upper) %>% unique(),
                    aes(xmin = lower, xmax = upper, y = height_errorbar), width = 2*height_errorbar, 
                    orientation = "y", lty = 1, lwd = 0.8) + 
      geom_vline(aes(xintercept = true_value, alpha = true_value_NA,
                     col = in_interval), lty=2, lwd = 0.8) +
      scale_alpha_manual(values = c(1,0)) +
      scale_color_manual(values = c('#19323C','#A93F55')) +
      theme_lg() + 
      facet_grid(.~season, scales = 'free') +
      theme(legend.position = 'none') +
      labs(y = var_label, x = '')
    
  }
  
}







