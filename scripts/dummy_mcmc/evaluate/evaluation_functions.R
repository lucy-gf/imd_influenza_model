#### RELATIVE CONTRIBUTION FUNCTIONS #### 

figure_filename <- function(string){
  paste0('figures/dummy_mcmc/evaluation/',string,'_',
         COMPARISON_METHOD, 
         ifelse(COMPARISON_METHOD == 'imd', BASE_IMD, ''),
         '_',
         saving_vector_str_eval,'.png')
}

#### FUNCTION TO OUTPUT INFECTIONS AND SURVEILLANCE ####

make_epids <- function(matrix,
                       i, 
                       subtype_i,
                       timescale = c('daily','weekly','seasonal')[1],
                       vaccine_data = vaccinated_data,
                       contact_matrix = pc_cm,
                       epid_periods = known_pars$epid_periods,
                       splines_varying = T
                       ){
  
  # set IMD variance to 0 if necessary
  if(!splines_varying){
    matrix <- matrix %>% mutate(across(contains('imd_spline'), ~ 0))
  }
  
  # set year
  start_of_season_i <- (years_to_i %>% filter(epidemic == i))$year
  
  # select specific vaccination & demographic data
  vaccinated_pop_seasonal <- vaccine_data %>% 
    filter(start_of_season == start_of_season_i,
           subtype == subtype_i) %>% 
    arrange(start_of_season, desc(risk_level), imd_quintile, age_grp)
  
  ## should be ordered by IMD then age
  if(vaccinated_pop_seasonal$imd_quintile[2] != 1){warning('vaccinated_data in wrong order')}
  if(vaccinated_pop_seasonal$age_grp[2] != age_labels[2]){warning('vaccinated_data in wrong order')}
  
  # population sizes
  pop_stratified <- vaccinated_pop_seasonal$pop 
  pop_vaccinated <- vaccinated_pop_seasonal$vaccinated_population
  VE_INF <- vaccinated_pop_seasonal$VE_INF
  
  tot_pop <- sum(imd_age_pop$pop)
  if(!all.equal(sum(pop_stratified), tot_pop)){warning('pop not adding up')}
  
  surv_data_out_all <- data.table()
  
  # run for each row of input data
  for(k in 1:nrow(matrix)){
    
    data <- matrix[k, ]
    
    # set input parameters
    init_infected_num <- 10^(data$init_infected)
    init_infected_vec <- (pop_stratified - pop_vaccinated)*init_infected_num/(tot_pop-sum(pop_vaccinated))
    if(!all.equal(sum(init_infected_vec), init_infected_num)){warning('init infected not adding up')}
    
    susceptibility_vec <- fcn_assign_ages(
      data$children_susceptibility,
      data$adults_susceptibility,
      data$older_adults_susceptibility,
      age_labels
    )
    
    # run epidemic
    time_series <- run_model(
      pop = pop_stratified,
      I0 = init_infected_vec,
      vacc_cov = pop_vaccinated,
      ve_inf = VE_INF,
      cm = contact_matrix,
      trans = data$transmissibility,
      susc = susceptibility_vec,
      lat_per = epid_periods[1],
      inf_per = epid_periods[2]
    )
    
    if(timescale == 'daily'){
      time_series[, t := t]
    }
    if(timescale == 'weekly'){
      time_series[, t := ceiling(t/7)]
    }
    if(timescale == 'seasonal'){
      time_series[, t := 0]
    }
    
    time_series <- time_series[, lapply(.SD, sum), 
                               by = c('t', 'age_grp', 'imd_quintile', 'risk_level', 'vaccinated')]
    
    ## make surveillance rates
    
    ## column names
    primary_names <- paste0('primary_imd_', 1:5)
    secondary_names <- paste0('secondary_imd_', 1:5)
    
    ## apply imd_spline function
    rep_rates <- data %>% 
      bind_cols(pmap(list(data$imd_spline_primary_1, data$imd_spline_primary_2),
                     function(x, y) {
                       result <- imd_spline(c(x, y))
                       setNames(as.list(result), primary_names)
                     }) %>% bind_rows()) %>% 
      bind_cols(pmap(list(data$imd_spline_secondary_1, data$imd_spline_secondary_2),
                     function(x, y) {
                       result <- imd_spline(c(x, y))
                       setNames(as.list(result), secondary_names)
                     }) %>% bind_rows()) 
    
    age_risk_rates <- rep_rates %>% 
      select(contains('rate')) %>% mutate(epidemic = i) %>% 
      pivot_longer(!epidemic) %>%
      mutate(care_setting = case_when(substr(name, 1, 1) == 'p' ~ 'primary_rate', T ~ 'secondary_rate'),
             risk_level = case_when(grepl('low', name) ~ 'low', T ~ 'high'),
             broad_age = case_when(grepl('children', name) ~ 'children', 
                                   grepl('older_adults', name) ~ 'older_adults', 
                                   T ~ 'adults')) 
    
    if(SUBTYPE_SPEC_RATES){
      age_risk_rates <- age_risk_rates %>% mutate(
        epidemic_of_season = as.numeric(substr(name, nchar(name), nchar(name)))) 
    }else{
      age_risk_rates <- rbind(age_risk_rates %>% mutate(epidemic_of_season = 1),
                              age_risk_rates %>% mutate(epidemic_of_season = 2)) %>% 
        filter(!(epidemic == 3 & epidemic_of_season == 2))
    }
    
    age_risk_rates <- age_risk_rates %>% 
      select(!name) %>% 
      left_join(subtype_seasons, by = c('epidemic','epidemic_of_season')) %>% 
      filter(subtype == subtype_i) 
    
    imd_rates <- rep_rates %>% mutate(epidemic = i) %>% 
      select(contains('ary_imd'), epidemic) %>%
      pivot_longer(!c(epidemic)) %>% 
      mutate(care_setting = case_when(substr(name, 1, 1) == 'p' ~ 'primary_rate', T ~ 'secondary_rate'),
             imd_quintile = as.factor(gsub('primary_imd_|secondary_imd_','',name))) %>% 
      select(!name)
    
    mcmc_surveillance_rates <- full_join(
      age_risk_rates, imd_rates, by = c('epidemic','care_setting'), relationship = "many-to-many"
    ) %>% mutate(value = value.x*value.y) %>% select(!c(value.x, value.y))
    
    mcmc_surveillance_rates_w <- mcmc_surveillance_rates %>% 
      pivot_wider(names_from = 'care_setting', values_from = value)
    
    mcmc_surveillance_rates_w$broad_age <- factor(
      mcmc_surveillance_rates_w$broad_age, 
      levels = c('children','adults','older_adults')
    )
    
    vacc_data_add <- data.table(vaccine_data %>% 
                                  select(age_grp, imd_quintile, risk_level, start_of_season, 
                                         subtype, VE_INF, VE_HOSP) %>% 
                                  mutate(epidemic = start_of_season - min(years_to_i$year) + 1,
                                         imd_quintile = as.factor(imd_quintile)) %>% 
                                  filter(subtype == subtype_i, epidemic == i))
    
    # add surveillance data
    surv_data <- copy(data.table(time_series))
    surv_data <- surv_data[broad_ages, on = 'age_grp']
    surv_data <- surv_data[mcmc_surveillance_rates_w, 
                                       on = c('broad_age','imd_quintile','risk_level')]
    # surv_data <- surv_data[data.table(known_pars$proportion_observed %>% mutate(imd_quintile = as.factor(imd_quintile))), 
    #                                    on = c('age_grp','imd_quintile','risk_level')] # not interested in scaling down to OpenSAFELY coverage now
    surv_data <- surv_data[vacc_data_add, 
                                       on = c('age_grp','imd_quintile','risk_level','epidemic','subtype')]
    
    # scale down IHR for ineffectively vaccinated infections
    surv_data <- surv_data[vaccinated == F, ve_hosp_multiplier := 1]
    surv_data <- surv_data[vaccinated == T, ve_hosp_multiplier := (1 - VE_HOSP)/(1 - VE_INF)]
    # if VE_HOSP < VE_INF, assume no protection against hospitalisation
    surv_data <- surv_data[ve_hosp_multiplier > 1, ve_hosp_multiplier := 1]
    
    surv_data <- surv_data[vaccinated == F, secondary_rate := secondary_rate]
    surv_data <- surv_data[vaccinated == T, secondary_rate := ve_hosp_multiplier*secondary_rate]
    
    surv_data[, ve_hosp_multiplier := NULL]
    
    # make primary and secondary counts
    surv_data[, expected_primary := infections*primary_rate]
    surv_data[, expected_secondary := infections*secondary_rate]
    
    # add delays 
    if(timescale == 'daily'){
      surv_data <- surv_data[, expected_primary := shift(expected_primary, n = 7*known_pars$primary_care_delay, fill = 0),
                             by = .(age_grp, imd_quintile, risk_level, vaccinated)]
      surv_data <- surv_data[, expected_secondary := shift(expected_secondary, n = 7*known_pars$secondary_care_delay, fill = 0),
                             by = .(age_grp, imd_quintile, risk_level, vaccinated)]
    }
    if(timescale == 'weekly'){
      surv_data <- surv_data[, expected_primary := shift(expected_primary, n = known_pars$primary_care_delay, fill = 0),
                             by = .(age_grp, imd_quintile, risk_level, vaccinated)]
      surv_data <- surv_data[, expected_secondary := shift(expected_secondary, n = known_pars$secondary_care_delay, fill = 0),
                             by = .(age_grp, imd_quintile, risk_level, vaccinated)]
    }
                                                                 
    surv_data_out <- surv_data[, c('t','age_grp','imd_quintile','risk_level','vaccinated','infections','expected_primary','expected_secondary')]
    
    surv_data_out[, matrix_row := k]
    
    surv_data_out_all <- rbind(surv_data_out_all, surv_data_out)
    
  }
  
  surv_data_out_all[, epidemic := i][, subtype := subtype_i]
  
  return(surv_data_out_all)
  
}

### PLOT AGGREGATE NUMBER OF INFECTIONS ETC. BY IMD QUINTILE 

plot_epid_data <- function(epids){
  
  title <- paste0(ifelse(AGE_STRUCTURE_VARYING, '', 'Age fixed, '),
                  ifelse(RISK_PROPS_VARYING, '', 'Risk proportions fixed, '),
                  ifelse(VACCINE_COV_VARYING, '', 'Vaccine uptake fixed, '),
                  ifelse(CONTACT_RATES_VARYING, '', 'Contact rates fixed, '),
                  ifelse(IMD_SPLINES_VARYING, '', 'IGPR/IHR splines fixed, '),
                  'dummy')
  title <- gsub(', dummy', ifelse(COMPARISON_METHOD == 'mean', ' (at mean)', paste0(' (at IMD ', BASE_IMD, ')')), title)
  if(title == 'dummy'){title <- 'All parameters varying by IMD quintile'}
  
  id_vars <- c('epidemic','subtype','imd_quintile')
  
  mult_epidemic <- (n_distinct(epids$epidemic) > 1)
  mult_subtype <- (n_distinct(epids$subtype) > 1)
  
  plot_dat <- epids %>% group_by(!!!syms(id_vars), matrix_row, age_grp) %>% 
    summarise(infections = sum(infections),
              primary_care = sum(expected_primary),
              secondary_care = sum(expected_secondary)) %>% 
    pivot_longer(!c(epidemic, subtype, imd_quintile, matrix_row, age_grp)) %>% 
    group_by(!!!syms(id_vars), age_grp, name) %>% 
    mutate(median = median(value), l95 = quantile(value, 0.025), u95 = quantile(value, 0.975)) %>% 
    left_join(imd_age_pop %>% mutate(imd_quintile = factor(imd_quintile)), 
              by = c('age_grp','imd_quintile')) %>% 
    mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) 
  
  using_true_epids <- (sum(plot_dat$l95 - plot_dat$u95) == 0)
  
  cat('-------\n', ifelse(using_true_epids, 'TRUE VALUES', 'POSTERIOR VALUES'), '\n', title, '\n-------\n')
  
  if(using_true_epids){
    p1 <- epids %>% group_by(!!!syms(id_vars), matrix_row) %>% 
      summarise(infections = sum(infections),
                primary_care = sum(expected_primary),
                secondary_care = sum(expected_secondary)) %>% 
      pivot_longer(!c(epidemic, subtype, imd_quintile, matrix_row)) %>% 
      group_by(!!!syms(id_vars), name) %>% 
      summarise(median = median(value), l95 = quantile(value, 0.025), u95 = quantile(value, 0.975)) %>% 
      left_join(imd_age_pop %>% mutate(imd_quintile = factor(imd_quintile)) %>% 
                  group_by(imd_quintile) %>% summarise(pop = sum(pop)), 
                by = c('imd_quintile')) %>% 
      mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
      ggplot() + 
      geom_bar(aes(imd_quintile, 1000*median/pop, fill = imd_quintile),
               stat = 'identity', position = 'dodge') +
      # geom_errorbar(aes(imd_quintile, ymin = 1000*l95/pop, ymax = 1000*u95/pop, group = imd_quintile),
      #               position = position_dodge(width = 0.9), width = 0.4, col = 1) + 
      scale_fill_manual(values = imd_quintile_colors) +
      theme_lg() + facet_wrap(name ~ ., scales = 'free') + 
      labs(x = 'IMD quintile', y = 'Outcomes per 1,000', fill = 'IMD') +
      ggtitle(title)
    
    p2 <- ggplot(plot_dat %>% select(!c(matrix_row, value)) %>% unique()) + 
      geom_point(aes(age_grp, 1000*median/pop, col = imd_quintile), alpha = 1,
                  position = position_dodge(width=0.9)) +
      ylim(c(0,NA)) + 
      scale_color_manual(values = imd_quintile_colors) + 
      theme_lg() + facet_grid(name ~ ., scales = 'free') + 
      labs(x = 'Age group', y = 'Outcomes per 1,000 population', col = 'IMD') + 
      theme(legend.position = 'none')  
  }else{
    p1 <- epids %>% group_by(!!!syms(id_vars), matrix_row) %>% 
      summarise(infections = sum(infections),
                primary_care = sum(expected_primary),
                secondary_care = sum(expected_secondary)) %>% 
      pivot_longer(!c(epidemic, subtype, imd_quintile, matrix_row)) %>% 
      group_by(!!!syms(id_vars), name) %>% 
      summarise(median = median(value), l95 = quantile(value, 0.025), u95 = quantile(value, 0.975)) %>% 
      left_join(imd_age_pop %>% mutate(imd_quintile = factor(imd_quintile)) %>% 
                  group_by(imd_quintile) %>% summarise(pop = sum(pop)), 
                by = c('imd_quintile')) %>% 
      mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
      ggplot() + 
      geom_bar(aes(imd_quintile, 1000*median/pop, fill = imd_quintile),
               stat = 'identity', position = 'dodge') +
      geom_errorbar(aes(imd_quintile, ymin = 1000*l95/pop, ymax = 1000*u95/pop, group = imd_quintile),
                    position = position_dodge(width = 0.9), width = 0.4, col = 1) + 
      scale_fill_manual(values = imd_quintile_colors) +
      theme_lg() + facet_wrap(name ~ ., scales = 'free') + 
      labs(x = 'IMD quintile', y = 'Outcomes per 1,000', fill = 'IMD') +
      ggtitle(title)
    
    p2 <- ggplot(plot_dat) + 
      geom_jitter(aes(age_grp, 1000*value/pop, col = imd_quintile), alpha = 0.3,
                  position = position_jitterdodge(dodge.width=0.9, jitter.width=0.5)) +
      geom_errorbar(data = plot_dat %>% select(!c(matrix_row, value)) %>% unique(),
                    aes(age_grp, ymin = 1000*median/pop, ymax = 1000*median/pop, group = imd_quintile),
                    position = position_dodge(width = 0.9), col = 1) + 
      ylim(c(0,NA)) + 
      scale_color_manual(values = imd_quintile_colors) + 
      theme_lg() + facet_grid(name ~ ., scales = 'free') + 
      labs(x = 'Age group', y = 'Outcomes per 1,000 population', col = 'IMD') + 
      theme(legend.position = 'none')
  }
  
  if(mult_epidemic & mult_subtype){
    p1 <- p1 + facet_grid(name ~ subtype_season, scales = 'free_y')
    p2 <- p2 + facet_grid(name ~ subtype_season, scales = 'free_y')
  }
  
  # add upper limits (manual as varies by facet/"name")
  ylim_df_agg <- data.frame(name = c('infections','primary_care','secondary_care'),
                        y = c(150, 10, 3.5))
  ylim_df <- data.frame(name = c('infections','primary_care','secondary_care'),
                        y = c(250, 22, 10))
  
  p1 <- p1 + geom_hline(data = ylim_df_agg, aes(yintercept = y), alpha = 0)
  p2 <- p2 + geom_hline(data = ylim_df, aes(yintercept = y), alpha = 0)
  
  p1 + p2 + plot_layout(guides = 'collect', nrow = 2, heights = c(1,3)) 
  
}


#### FUNCTION TO COMPARE TWO SCENARIOS ####

comparison_func <- function(string_A,
                            string_B,
                            comp_method){
  
  list_A <- readRDS(paste0("output/data/evaluation_data_", comp_method, "_", string_A, ".rds"))
  list_B <- readRDS(paste0("output/data/evaluation_data_", comp_method, "_", string_B, ".rds"))
  
  true_A <- list_A[[1]][[2]]
  true_B <- list_B[[1]][[2]]
  
  post_A <- list_A[[2]]
  post_B <- list_B[[2]]
  
  ## aggregate, merge
  true_agg_A <- true_A %>% 
    group_by(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop) %>% 
    summarise(infections = sum(infections),
              primary_care = sum(expected_primary),
              secondary_care = sum(expected_secondary)) %>% 
    pivot_longer(!c(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop)) %>% 
    rename(value_A = value)
  
  true_agg_B <- true_B %>% 
    group_by(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop) %>% 
    summarise(infections = sum(infections),
              primary_care = sum(expected_primary),
              secondary_care = sum(expected_secondary)) %>% 
    pivot_longer(!c(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop)) %>% 
    rename(value_B = value)
  
  true_comp <- true_agg_A %>% left_join(true_agg_B, 
                                        by = colnames(true_agg_B)[colnames(true_agg_B) != 'value_B']) %>% 
    rename(outcome = name)
  
  post_agg_A <- post_A %>% 
    group_by(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop) %>% 
    summarise(infections = sum(infections),
              primary_care = sum(expected_primary),
              secondary_care = sum(expected_secondary)) %>% 
    pivot_longer(!c(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop)) %>% 
    rename(value_A = value)
  
  post_agg_B <- post_B %>% 
    group_by(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop) %>% 
    summarise(infections = sum(infections),
              primary_care = sum(expected_primary),
              secondary_care = sum(expected_secondary)) %>% 
    pivot_longer(!c(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop)) %>% 
    rename(value_B = value)
  
  post_comp <- post_agg_A %>% left_join(post_agg_B, by = colnames(post_agg_B)[colnames(post_agg_B) != 'value_B']) %>% 
    rename(outcome = name)
  
  return(list(true_comp, post_comp))
  
}







