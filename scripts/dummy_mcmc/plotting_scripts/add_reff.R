#### ADD Reff #### 

message('Adding Reff')
unique_df <- unique(mcmc_samples_filtered[, ..posterior_cols])

# if(save_all_flag){
  # only do every 100th unique row of mcmc_samples_filtered
  # Reff_filter <- 100
  # unique_df <- unique_df[Reff_filter*(1:(nrow(unique_df)/Reff_filter)),]
# }

pb <- txtProgressBar(min = 1, max = nrow(unique_df), style = 3)

for(i in 1:nrow(unique_df)){
  
  row <- unique_df[i, ]
  
  R1 <- R0_func(susceptibility = fcn_assign_ages(row$children_susceptibility_epid_1,
                                                 row$adults_susceptibility_epid_1,
                                                 row$older_adults_susceptibility_epid_1,
                                                 age_labels),
                inf_period = known_pars$epid_periods[2],
                beta_in = row$transmissibility_epid_1,
                cm_in = cm)
  
  mcmc_samples_filtered[transmissibility_epid_1 == row$transmissibility_epid_1 &
                          children_susceptibility_epid_1 == row$children_susceptibility_epid_1 & 
                          adults_susceptibility_epid_1 == row$adults_susceptibility_epid_1 &
                          older_adults_susceptibility_epid_1 == row$older_adults_susceptibility_epid_1,
                        Reff_epid_1 := R1]
  
  if('children_susceptibility_epid_2' %in% colnames(row)){
    
    R2 <- R0_func(susceptibility = fcn_assign_ages(row$children_susceptibility_epid_2,
                                                   row$adults_susceptibility_epid_2,
                                                   row$older_adults_susceptibility_epid_2,
                                                   age_labels),
                  inf_period = known_pars$epid_periods[2],
                  beta_in = row$transmissibility_epid_2,
                  cm_in = cm)
    
    mcmc_samples_filtered[transmissibility_epid_2 == row$transmissibility_epid_2 &
                            children_susceptibility_epid_2 == row$children_susceptibility_epid_2 &
                            adults_susceptibility_epid_2 == row$adults_susceptibility_epid_2 &
                            older_adults_susceptibility_epid_2 == row$older_adults_susceptibility_epid_2,
                          Reff_epid_2 := R2]
    
  }

  # Print progress
  setTxtProgressBar(pb, i)
  
}
close(pb)


