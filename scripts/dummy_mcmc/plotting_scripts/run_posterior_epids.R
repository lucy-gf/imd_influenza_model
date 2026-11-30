
#### RUN EPIDEMICS ####

cat('\nRunning fitted epidemics (', nrow(post_wide), ' total): ', sep = '')

fitted_epidemics <- list()

for(season_i in unique(post_wide$season)){ 
  
  cat('\n\n', season_i)
  
  start_of_season_i <- as.numeric(substr(season_i, 1, 4))
  
  # data to be run
  epids_to_run <- post_wide[season == season_i & !is.na(subtype)]
  
  # how many epidemics (subtypes) in that season
  subtypes_to_run <- unique(epids_to_run$subtype[!is.na(epids_to_run$subtype)])
  n_epids_to_run <- length(subtypes_to_run)
  
  for(subtype_i in subtypes_to_run){
    
    cat('\n', subtype_i, '\n')
    
    vaccinated_pop_seasonal <- vaccinated_data %>% 
      filter(start_of_season == start_of_season_i,
             subtype == subtype_i) %>% 
      arrange(start_of_season, desc(risk_level), imd_quintile, age_grp)
    
    ## should be ordered by IMD then age
    if(vaccinated_pop_seasonal$imd_quintile[2] != 1){warning('vaccinated_data in wrong order')}
    if(vaccinated_pop_seasonal$age_grp[2] != age_labels[2]){warning('vaccinated_data in wrong order')}
    
    # population sizes (done here as may become season-specific)
    pop_stratified <- vaccinated_pop_seasonal$pop 
    pop_vaccinated <- vaccinated_pop_seasonal$vaccinated_population
    VE_INF <- vaccinated_pop_seasonal$VE_INF
    
    tot_pop <- sum(imd_age_pop$pop)
    if(!all.equal(sum(pop_stratified), tot_pop)){warning('pop not adding up')}
    
    epids_to_run_subtype <- epids_to_run[subtype == subtype_i, ]
    
    for(i in 1:nrow(epids_to_run_subtype)){
      
      data <- epids_to_run_subtype[i, ]
      
      init_infected_num <- 10^(data$init_infected)
      init_infected_vec <- (pop_stratified - pop_vaccinated)*init_infected_num/(tot_pop-sum(pop_vaccinated))
      if(!all.equal(sum(init_infected_vec), init_infected_num)){warning('init infected not adding up')}
      
      susceptibility_vec <- fcn_assign_ages(
        data$children_susceptibility,
        data$adults_susceptibility,
        data$older_adults_susceptibility,
        age_labels
      )
      
      time_series <- run_model(
        pop = pop_stratified,
        I0 = init_infected_vec,
        vacc_cov = pop_vaccinated,
        ve_inf = VE_INF,
        cm = pc_cm,
        trans = data$transmissibility,
        susc = susceptibility_vec,
        lat_per = known_pars$epid_periods[1],
        inf_per = known_pars$epid_periods[2]
      )
      
      time_series <- time_series[, lapply(.SD, sum), 
                                 by = c('t', 'age_grp', 'imd_quintile', 'risk_level', 'vaccinated')]
      
      time_series[, epidemic := data$epidemic]
      
      select_data_cols <- c(admin_cols,'season','year','subtype')
      data_join <- data[, ..select_data_cols]
      time_series <- time_series[data_join, on = 'epidemic']
      
      fitted_epidemics[[season_i]][[subtype_i]][[i]] <- time_series
      
      if(i %% 10 == 0){cat(i, ', ', sep = '')}
      
    }
  }
  
}

fitted_epidemics_rbind <- data.table()
for(i in 1:length(fitted_epidemics)){
  for(k in 1:length(fitted_epidemics[[i]])){
    
    fitted_epidemics_rbind <- rbind(fitted_epidemics_rbind,
                                    rbindlist(fitted_epidemics[[i]][[k]]))
    
  }
}

