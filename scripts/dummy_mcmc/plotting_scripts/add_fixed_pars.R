#### ADD UNFITTED (FIXED) PARS ####

pf <- data.frame(joining_name = names(output_details_file$pars_to_fit),
                 fitted = unname(unlist(c(output_details_file$pars_to_fit))))

epid_pars <- epid_pars %>% left_join(pf, by = 'joining_name') %>% 
  mutate(fitted = case_when(is.na(fitted) ~ F, T ~ fitted))

true_unfitted_pars <- epid_pars %>% filter(!fitted, name != 'Reff') %>% 
  select(epidemic, joining_name, value) %>% unique() %>% 
  pivot_wider(names_from = joining_name, values_from = value) 

if(! (1 %in% unique(mcmc_samples$epidemic) | 
      2 %in% unique(mcmc_samples$epidemic))){
  true_unfitted_pars <- true_unfitted_pars %>% select(!contains('_epid_2'))
}

if(output_details_file$risk_ratios_fixed){
  true_unfitted_pars <- true_unfitted_pars %>% 
    select(!contains('_high'))
}

##

fitted_pars <- unique((epid_pars %>% filter(fitted))$name)
fitted_pars <- fitted_pars[substr(fitted_pars, 1, 4) != 'Reff']
fitted_pars_subtype_spec <- fitted_pars[!grepl('imd_spline', fitted_pars)]
if(!SUBTYPE_SPEC_RATES){fitted_pars_subtype_spec <- fitted_pars_subtype_spec[!grepl('_rate_', fitted_pars_subtype_spec)]}
fitted_pars_not_subtype_spec <- fitted_pars[fitted_pars %notin% fitted_pars_subtype_spec]
posterior_cols <- if(1 %in% unique(mcmc_samples$epidemic) | 
                     2 %in% unique(mcmc_samples$epidemic)){
  c(paste0(fitted_pars_subtype_spec, '_epid_1'),
    paste0(fitted_pars_subtype_spec, '_epid_2'), 
    fitted_pars_not_subtype_spec)}else{
      c(paste0(fitted_pars_subtype_spec, '_epid_1'),
        fitted_pars_not_subtype_spec)
    }

admin_cols <- c('logposterior', 'loglikelihood', 'logprior',
                'gp_likelihood', 'hospital_likelihood', 'subtype_likelihood',
                'job', 'chain', 'iteration', 'epidemic')
colnames(mcmc_samples) <- c(posterior_cols,
                            admin_cols)

mcmc_samples <- mcmc_samples %>% left_join(true_unfitted_pars, by = c('epidemic'))