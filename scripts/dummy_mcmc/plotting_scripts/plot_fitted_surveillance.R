#### FITTED SURVEILLANCE DATA ####

if(nrow(mcmc_surveillance_rates_w %>% filter(risk_level == 'high')) == 0){
  stop('Not set up for RISK_RATIOS_FIXED == T')
}

## MERGE DATA SOURCES ##

vacc_data_add <- data.table(vaccinated_data %>% 
                              select(age_grp, imd_quintile, risk_level, start_of_season, 
                                     subtype, VE_INF, VE_HOSP) %>% 
                              mutate(epidemic = start_of_season - year(min(fitted_epidemics_rbind$date)) + 1,
                                     imd_quintile = as.factor(imd_quintile),
                                     subtype_season = paste0(subtype, '_', epidemic)))

vacc_data_add <- vacc_data_add %>% 
  filter(subtype_season %in% unique(paste0(fitted_epidemics_surv$subtype, '_', fitted_epidemics_surv$epidemic)))

## TRUE EXPECTED SURVEILLANCE DATA (IE MEAN, NOT SAMPLED) ##

true_rates <- epid_pars %>% filter(name %like% 'care_rate') %>% 
  select(season, epidemic, subtype, name, value) %>% 
  mutate(broad_age = case_when(grepl('older',name) ~ 'older_adults',
                               grepl('children',name) ~ 'children',
                               T ~ 'adults'),
         risk_level = case_when(grepl('high',name) ~ 'high',
                               T ~ 'low'),
         setting = case_when(grepl('primary',name) ~ 'primary_care_true',
                               grepl('secondary',name) ~ 'secondary_care_true')) %>% 
  select(!name) %>% pivot_wider(names_from = setting, values_from = value) %>% 
  left_join(data.frame(age_grp = age_labels, broad_age = fcn_assign_ages('children','adults','older_adults',age_labels)),
            by = 'broad_age', relationship = 'many-to-many') %>% select(!broad_age)

true_imd <- epid_pars %>% filter(name %like% 'spline') %>% 
  select(season, epidemic, subtype, name, value) %>% 
  pivot_wider(names_from = name, values_from = value) 
true_imd <- true_imd %>% 
  bind_cols(pmap(list(true_imd$imd_spline_primary_1, true_imd$imd_spline_primary_2),
               function(x, y) {
                 result <- imd_spline(c(x, y))
                 setNames(as.list(result), primary_names)
               }) %>% bind_rows()) %>% 
  bind_cols(pmap(list(true_imd$imd_spline_secondary_1, true_imd$imd_spline_secondary_2),
                 function(x, y) {
                   result <- imd_spline(c(x, y))
                   setNames(as.list(result), secondary_names)
                 }) %>% bind_rows()) %>% 
  select(!contains('imd_spline')) %>% 
  pivot_longer(!c(season, epidemic, subtype)) %>% 
  mutate(setting = case_when(grepl('primary',name) ~ 'primary_imd',
                             grepl('secondary',name) ~ 'secondary_imd'),
         imd_quintile = as.numeric(gsub("primary_imd_|secondary_imd_", "", name))) %>% 
  select(!name) %>% 
  pivot_wider(names_from = setting, values_from = value)

true_rates <- true_rates %>% left_join(true_imd, by = c('season','epidemic','subtype'),
                                       relationship = 'many-to-many') %>% 
  mutate(primary_care_true = primary_care_true*primary_imd,
         secondary_care_true = secondary_care_true*secondary_imd) %>% 
  select(!c(primary_imd,secondary_imd)) %>% mutate(imd_quintile = as.factor(imd_quintile))
true_rates <- data.table(true_rates)

true_exp_surveillance <- rbindlist(true_infections_list) %>% 
  mutate(epidemic = rep(c(1,1,2,2,3), each = nrow(true_infections_list[[1]]))) %>% 
  left_join(true_rates, by = c('age_grp','imd_quintile','risk_level','subtype','epidemic')) %>% 
  left_join(known_pars$proportion_observed %>% mutate(imd_quintile = as.factor(imd_quintile)),
            by = c('age_grp','imd_quintile','risk_level')) %>% 
  left_join(vacc_data_add, by = c('age_grp','imd_quintile','risk_level','epidemic','subtype')) %>% 
  mutate(ve_hosp_multiplier = (1 - VE_HOSP)/(1 - VE_INF)) %>% 
  mutate(ve_hosp_multiplier = case_when(ve_hosp_multiplier > 1 ~ 1,
                                        T ~ ve_hosp_multiplier)) %>% 
  mutate(secondary_care_true = case_when(vaccinated ~ secondary_care_true*ve_hosp_multiplier,
                                         T ~ secondary_care_true)) %>% 
  mutate(true_primary = primary_care_true*infections*OS_COVERAGE,
         true_secondary = secondary_care_true*infections*OS_COVERAGE) %>% 
  mutate(date = last_monday(t + start_date)) %>% 
  group_by(date, age_grp, imd_quintile, risk_level, vaccinated, subtype, epidemic) %>% 
  summarise(true_primary = sum(true_primary),
            true_secondary = sum(true_secondary))

## MAKE DATA

fitted_surv_dat <- copy(data.table(fitted_epidemics_surv))
fitted_surv_dat <- fitted_surv_dat[broad_ages, on = 'age_grp']
fitted_surv_dat <- fitted_surv_dat[mcmc_surveillance_rates_w, 
                                   on = c('broad_age','imd_quintile','risk_level','chain_it_id','epidemic','subtype')]
fitted_surv_dat <- fitted_surv_dat[data.table(known_pars$proportion_observed %>% mutate(imd_quintile = as.factor(imd_quintile))), 
                                   on = c('age_grp','imd_quintile','risk_level')]
fitted_surv_dat <- fitted_surv_dat[vacc_data_add, 
                                   on = c('age_grp','imd_quintile','risk_level','epidemic','subtype')]
  
# scale down IHR for ineffectively vaccinated infections
fitted_surv_dat <- fitted_surv_dat[vaccinated == F, ve_hosp_multiplier := 1]
fitted_surv_dat <- fitted_surv_dat[vaccinated == T, ve_hosp_multiplier := (1 - VE_HOSP)/(1 - VE_INF)]
# if VE_HOSP < VE_INF, assume no protection against hospitalisation
fitted_surv_dat <- fitted_surv_dat[ve_hosp_multiplier > 1, ve_hosp_multiplier := 1]

fitted_surv_dat <- fitted_surv_dat[vaccinated == F, secondary_rate := secondary_rate]
fitted_surv_dat <- fitted_surv_dat[vaccinated == T, secondary_rate := ve_hosp_multiplier*secondary_rate]

fitted_surv_dat[, ve_hosp_multiplier := NULL]

fitted_surv_dat[, observed_primary := infections*primary_rate*OS_COVERAGE]
fitted_surv_dat[, observed_secondary := infections*secondary_rate*OS_COVERAGE]

fitted_surv_dat <- fitted_surv_dat[true_exp_surveillance, on = c('date','age_grp','imd_quintile','risk_level',
                                                                 'vaccinated','epidemic','subtype')]

fitted_surv_dat_cols <- fitted_surv_dat[, c('chain_it_id', 'date', 'age_grp', 'imd_quintile', 'risk_level',
                                            'observed_primary','observed_secondary','true_primary','true_secondary')]
fitted_surv_dat_cols <- fitted_surv_dat_cols[, lapply(.SD, sum), by = c('chain_it_id', 'date', 'age_grp', 'imd_quintile', 'risk_level')]      

# add delays
fitted_surv_dat_cols_delayed <- fitted_surv_dat_cols[,
                                                     observed_primary := shift(observed_primary, n = known_pars$primary_care_delay, fill = 0),
                                                     by = .(chain_it_id, age_grp, imd_quintile, risk_level)]
fitted_surv_dat_cols_delayed <- fitted_surv_dat_cols_delayed[,
                                                             observed_secondary := shift(observed_secondary, n = known_pars$secondary_care_delay, fill = 0),
                                                     by = .(chain_it_id, age_grp, imd_quintile, risk_level)]
fitted_surv_dat_cols_delayed <- fitted_surv_dat_cols_delayed[,
                                                     true_primary := shift(true_primary, n = known_pars$primary_care_delay, fill = 0),
                                                     by = .(chain_it_id, age_grp, imd_quintile, risk_level)]
fitted_surv_dat_cols_delayed <- fitted_surv_dat_cols_delayed[,
                                                             true_secondary := shift(true_secondary, n = known_pars$secondary_care_delay, fill = 0),
                                                             by = .(chain_it_id, age_grp, imd_quintile, risk_level)]

# add true surveillance data
fitted_surv_dat_cols_delayed <- fitted_surv_dat_cols_delayed[data.table(surveillance_data %>% ungroup() %>% select(!index) %>% 
                                                          rename(date = week_start) %>% 
                                                          filter(date %in% unique(fitted_surv_dat_cols_delayed$date)) %>% 
                                                          mutate(imd_quintile = as.factor(imd_quintile))),
                                             on = c('date','age_grp','imd_quintile','risk_level')]

fitted_surv_dat_cols_delayed[, chain_it_id := NULL]

fitted_surv_agg <- rbind(
  fitted_surv_dat_cols_delayed[, lapply(.SD, median), by = c('date', 'age_grp', 'imd_quintile', 'risk_level', 'primary_care', 'secondary_care')][, measure := 'median'],
  fitted_surv_dat_cols_delayed[, lapply(.SD, max), by = c('date', 'age_grp', 'imd_quintile', 'risk_level', 'primary_care', 'secondary_care')][, measure := 'u'],
  fitted_surv_dat_cols_delayed[, lapply(.SD, min), by = c('date', 'age_grp', 'imd_quintile', 'risk_level', 'primary_care', 'secondary_care')][, measure := 'l'])

fitted_surv_agg <- fitted_surv_agg %>% 
  mutate(imd_quintile := paste0('IMD ', imd_quintile)) %>% 
  group_by(age_grp, imd_quintile, risk_level) 

fitted_primary_plot <- fitted_surv_agg %>%
  select(!c(observed_secondary, true_primary, true_secondary)) %>% 
  pivot_wider(names_from = measure, values_from = observed_primary) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=interaction(age_grp,risk_level), fill=risk_level), alpha=0.4) +
  geom_line(aes(date, median, group=interaction(age_grp,risk_level), col=risk_level)) +
  geom_point(aes(date, primary_care, group=interaction(age_grp,risk_level), col=risk_level), shape = 1, alpha = 0.6) +
  facet_grid(age_grp~imd_quintile, scales='free') + theme_bw() +
  theme(text = element_text(size=14)) +
  scale_x_date(breaks = "1 year", labels=date_format("%Y")) +
  labs(y = 'primary care', x = ''); fitted_primary_plot

fitted_secondary_plot <- fitted_surv_agg %>%
  select(!c(observed_primary, true_primary, true_secondary)) %>% 
  pivot_wider(names_from = measure, values_from = observed_secondary) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=interaction(age_grp,risk_level), fill=risk_level), alpha=0.4) +
  geom_line(aes(date, median, group=interaction(age_grp,risk_level), col=risk_level)) +
  geom_point(aes(date, secondary_care, group=interaction(age_grp,risk_level), col=risk_level), shape = 1, alpha = 0.6) +
  facet_grid(age_grp~imd_quintile, scales='free') + theme_bw() +
  theme(text = element_text(size=14)) +
  scale_x_date(breaks = "1 year", labels=date_format("%Y")) +
  labs(y = 'primary care', x = ''); fitted_secondary_plot

## SAVE PNGs
ggsave(plot = fitted_primary_plot,
       gsub('data/posterior_epidemics.rds',figure_filename('primary_data'),.args[length(.args)]),
       width = 16, height = 12)
fitted_secondary_plot
ggsave(plot = fitted_secondary_plot,
       gsub('data/posterior_epidemics.rds',figure_filename('secondary_data'),.args[length(.args)]),
       width = 16, height = 12)

# example plots (subgroups)

fitted_surv_agg %>%
  select(!c(observed_secondary, true_secondary)) %>% 
  filter(imd_quintile %in% c("IMD 1", "IMD 3"), age_grp %in% c('5-11')) %>% 
  mutate(imd_quintile = substr(imd_quintile, 5, 5)) %>% 
  pivot_wider(names_from = measure, values_from = c(observed_primary,true_primary)) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=observed_primary_l, ymax=observed_primary_u, group=interaction(age_grp,imd_quintile), fill=imd_quintile),
              alpha=0.4) +
  geom_line(aes(date, observed_primary_median, group=interaction(age_grp,imd_quintile), col=imd_quintile), lwd = 0.8) +
  geom_line(aes(date, true_primary_median, group=interaction(age_grp,imd_quintile), col=imd_quintile), lwd = 0.8, lty = 2) +
  geom_point(aes(date, primary_care, group=interaction(age_grp,imd_quintile), col=imd_quintile), size = 2) +
  geom_point(aes(date, primary_care, group=interaction(age_grp,imd_quintile)), size = 0.5, col = 'white') +
  facet_grid(risk_level~age_grp, scales='free') + theme_bw() +
  theme(text = element_text(size=12)) +
  scale_color_manual(values = imd_quintile_colors) +
  scale_fill_manual(values = imd_quintile_colors) +
  scale_x_date(breaks = "1 year", labels=date_format("%Y")) +
  labs(y = 'GP visits', x = '')
ggsave(gsub('data/posterior_epidemics.rds',figure_filename('example_kid_primary_data'),.args[length(.args)]),
       width = 12, height = 10)

fitted_surv_agg %>%
  select(!c(observed_primary, true_primary)) %>% 
  filter(imd_quintile %in% c("IMD 1", "IMD 3"), age_grp %in% c('5-11')) %>% 
  mutate(imd_quintile = substr(imd_quintile, 5, 5)) %>% 
  pivot_wider(names_from = measure, values_from = c(observed_secondary, true_secondary)) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=observed_secondary_l, ymax=observed_secondary_u, group=interaction(age_grp,imd_quintile), fill=imd_quintile), 
              alpha=0.4) +
  geom_line(aes(date, observed_secondary_median, group=interaction(age_grp,imd_quintile), col=imd_quintile), lwd = 0.8) +
  geom_line(aes(date, true_secondary_median, group=interaction(age_grp,imd_quintile), col=imd_quintile), lwd = 0.8, lty = 2) +
  geom_point(aes(date, secondary_care, group=interaction(age_grp,imd_quintile), col=imd_quintile), size = 2) +
  geom_point(aes(date, secondary_care, group=interaction(age_grp,imd_quintile)), size = 0.5, col = 'white') +
  facet_grid(risk_level~age_grp, scales='free') + theme_bw() +
  theme(text = element_text(size=12)) +
  scale_color_manual(values = imd_quintile_colors) +
  scale_fill_manual(values = imd_quintile_colors) +
  scale_x_date(breaks = "1 year", labels=date_format("%Y")) +
  labs(y = 'Hospitalisations', x = '')
ggsave(gsub('data/posterior_epidemics.rds',figure_filename('example_kid_secondary_data'),.args[length(.args)]),
       width = 12, height = 10)

