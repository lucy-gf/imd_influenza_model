
#### IHRs AND IGPRs ####

## turning spline posteriors into actual rates

## column names
primary_names <- paste0('primary_imd_', 1:5)
secondary_names <- paste0('secondary_imd_', 1:5)

## apply imd_spline function
rep_rates <- mcmc_samples_filtered_burned %>% 
  bind_cols(pmap(list(mcmc_samples_filtered_burned$imd_spline_primary_1, mcmc_samples_filtered_burned$imd_spline_primary_2),
                 function(x, y) {
                   result <- imd_spline(c(x, y))
                   setNames(as.list(result), primary_names)
                 }) %>% bind_rows()) %>% 
  bind_cols(pmap(list(mcmc_samples_filtered_burned$imd_spline_secondary_1, mcmc_samples_filtered_burned$imd_spline_secondary_2),
                 function(x, y) {
                   result <- imd_spline(c(x, y))
                   setNames(as.list(result), secondary_names)
                 }) %>% bind_rows()) %>% 
  mutate(chain_it_id = paste0(chain, '_', iteration)) 

age_risk_rates <- rep_rates %>% 
  select(contains('rate'), chain_it_id, epidemic) %>%
  pivot_longer(!c(chain_it_id,epidemic)) %>% 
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
  filter(!is.na(subtype)) # e.g. removing epidemic 2 of 2025

imd_rates <- rep_rates %>% 
  select(contains('ary_imd'), chain_it_id, epidemic) %>%
  pivot_longer(!c(chain_it_id,epidemic)) %>% 
  mutate(care_setting = case_when(substr(name, 1, 1) == 'p' ~ 'primary_rate', T ~ 'secondary_rate'),
         imd_quintile = as.factor(gsub('primary_imd_|secondary_imd_','',name))) %>% 
  select(!name)

mcmc_surveillance_rates <- full_join(
  age_risk_rates, imd_rates, by = c('chain_it_id','epidemic','care_setting'), relationship = "many-to-many"
) %>% mutate(value = value.x*value.y) %>% select(!c(value.x, value.y))

mcmc_surveillance_rates_w <- mcmc_surveillance_rates %>% 
  pivot_wider(names_from = 'care_setting', values_from = value)

mcmc_surveillance_rates_w$broad_age <- factor(
  mcmc_surveillance_rates_w$broad_age, 
  levels = c('children','adults','older_adults')
)
  
#### PLOT HEALTHCARE RATE ASCERTAINMENT #### 
# only if IHR/IGPR pars are fitted
if(nrow(mcmc_samples_filtered_burned %>% select(epidemic, contains('imd_spline'), contains('_rate')) %>% unique()) != 3){
  
  care_join_pars <- c('risk_level', 'imd_quintile', 'broad_age', 'name', 'season')
  if(SUBTYPE_SPEC_RATES){care_join_pars <- c(care_join_pars, 'subtype')}
  
  hc_rates_fitted <- mcmc_surveillance_rates_w %>% 
    pivot_longer(c(primary_rate, secondary_rate)) %>% 
    group_by(season, risk_level, broad_age, imd_quintile, name, epidemic_of_season, subtype) %>% 
    summarise(median = median(value),
              l = quantile(value, 0.025),
              u = quantile(value, 0.975)) %>% 
    left_join(unknown_pars$care_rates %>% 
                select(!contains('rel_')) %>% 
                left_join(broad_ages, by = 'age_grp') %>% 
                select(!age_grp) %>% unique() %>% 
                rename(primary_rate = gp_rate,
                       secondary_rate = hosp_rate) %>% 
                pivot_longer(c(primary_rate, secondary_rate)) %>% 
                rename(true_value = value) %>% mutate(imd_quintile = as.factor(imd_quintile)), 
              by = care_join_pars)
  
  hc_rates_fitted$broad_age <- factor(
    hc_rates_fitted$broad_age, 
    levels = c('children','adults','older_adults')
  )
  
  plot_healthcare_rates <- function(i){
    
    if(nrow(hc_rates_fitted %>% 
            filter(subtype == subtype_seasons$subtype[i],
                   season == subtype_seasons$season[i])) == 0){
      return()
    }
    
    hc_rates_fitted %>% 
      filter(subtype == subtype_seasons$subtype[i],
             season == subtype_seasons$season[i]) %>% 
      mutate(name = gsub('_rate', ' care', name),
             risk_level = paste0(risk_level, ' risk'),
             faceting_var = paste0(risk_level, ', ', name)) %>% 
      ggplot(aes(x = broad_age, group = imd_quintile, col = imd_quintile)) + 
      geom_errorbar(aes(ymin = l, ymax = u), width = 0.4,
                    position = position_dodge(width = 0.4), alpha=1) +
      geom_point(aes(y = median), #shape = 1, 
                 position = position_dodge(width = 0.4)) +
      geom_point(aes(y = true_value), shape = 4, size = 3, 
                 position = position_dodge(width = 0.4), stroke = 0.8) +
      theme_lg() +
      scale_color_manual(values = imd_quintile_colors) + 
      facet_wrap(faceting_var ~ ., scales = 'free', ncol = 2) + 
      # theme(legend.position = 'none') +
      scale_y_continuous(labels = scales::percent, limits = c(0,NA)) +
      labs(x = '', y = 'Healthcare attendance upon infection',
           color = 'IMD quintile',
           title = paste0(subtype_seasons$subtype[i], ', ', subtype_seasons$season[i]))
    
  }
  
  # filter to only the subtype-seasons which ran
  subtype_seasons_to_plot_vec <- unique((hc_rates_fitted %>% mutate(ss = paste0(season,'_',subtype)))$ss)
  subtype_seasons_to_plot <- subtype_seasons %>% ungroup() %>% 
    mutate(ss = paste0(season,'_',subtype)) %>% 
    mutate(rowid = 1:nrow(subtype_seasons),
           plot = ss %in% subtype_seasons_to_plot_vec)
  
  hc_plots <- map(.x = subtype_seasons_to_plot$rowid[subtype_seasons_to_plot$plot],
                  .f = plot_healthcare_rates)
  
  patchwork::wrap_plots(hc_plots) + plot_layout(guides = 'collect')
  ggsave(gsub('data/posterior_epidemics.rds',figure_filename('healthcare_attendance'),.args[length(.args)]),
         width = 22, height = 15)
}


