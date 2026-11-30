#### FITTED SURVEILLANCE DATA ####

## TODO This is not updated for risk_ratios_fixed (i.e. scaling up high risk IGPR/IHR)

fitted_surv_dat <- fitted_epidemics_surv %>% 
  left_join(broad_ages, by = 'age_grp') %>% 
  left_join(mcmc_surveillance_rates_w,
            by = c('broad_age','imd_quintile','risk_level','chain_it_id','epidemic','subtype')) %>% 
  left_join(known_pars$proportion_observed %>% mutate(imd_quintile = as.factor(imd_quintile)), 
            by = c('age_grp','imd_quintile','risk_level')) %>% 
  left_join(vaccinated_data %>% 
              select(age_grp, imd_quintile, risk_level, start_of_season, 
                     subtype, VE_INF, VE_HOSP) %>% 
              mutate(epidemic = start_of_season - year(fitted_epidemics_rbind$date[1]) + 1,
                     imd_quintile = as.factor(imd_quintile)),
            by = c('age_grp','imd_quintile','risk_level','epidemic','subtype')) %>% 
  # scale down IHR for ineffectively vaccinated infections
  mutate(
    ve_hosp_multiplier = case_when(
      !vaccinated ~ 1, vaccinated ~ (1 - VE_HOSP)/(1 - VE_INF)),
    # if VE_HOSP < VE_INF, assume no protection against hospitalisation
    ve_hosp_multiplier = case_when(
      ve_hosp_multiplier > 1 ~ 1, T ~ ve_hosp_multiplier),
    secondary_rate = case_when(
      !vaccinated ~ secondary_rate, vaccinated ~ ve_hosp_multiplier*secondary_rate)) %>% 
  select(!ve_hosp_multiplier) %>% 
  mutate(observed_primary = infections*primary_rate*OS_COVERAGE,
         observed_secondary = infections*secondary_rate*OS_COVERAGE) %>% 
  group_by(chain_it_id, date, age_grp, imd_quintile, risk_level) %>% 
  summarise(observed_primary = sum(observed_primary),
            observed_secondary = sum(observed_secondary)) %>% 
  left_join(surveillance_data %>% ungroup() %>% select(!index) %>% 
              rename(date = week_start) %>% 
              filter(date %in% unique(fitted_epidemics$date)) %>% 
              mutate(imd_quintile = as.factor(imd_quintile)), 
            by = c('date','age_grp','imd_quintile','risk_level')) 

fitted_surv_dat <- data.table(fitted_surv_dat)

fitted_surv_dat[, chain_it_id := NULL]

fitted_surv_agg <- rbind(
  fitted_surv_dat[, lapply(.SD, median), by = c('date', 'age_grp', 'imd_quintile', 'risk_level', 'primary_care', 'secondary_care')][, measure := 'median'],
  fitted_surv_dat[, lapply(.SD, max), by = c('date', 'age_grp', 'imd_quintile', 'risk_level', 'primary_care', 'secondary_care')][, measure := 'u'],
  fitted_surv_dat[, lapply(.SD, min), by = c('date', 'age_grp', 'imd_quintile', 'risk_level', 'primary_care', 'secondary_care')][, measure := 'l'])

fitted_surv_agg <- fitted_surv_agg %>% 
  mutate(imd_quintile := paste0('IMD ', imd_quintile)) %>% 
  group_by(age_grp, imd_quintile, risk_level) %>% 
  mutate(observed_primary = lag(observed_primary, default=0),
         observed_secondary = lag(lag(observed_secondary, default=0), default=0)) 

fitted_primary_plot <- fitted_surv_agg %>%
  select(!observed_secondary) %>% 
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
  select(!observed_primary) %>% 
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
fitted_primary_plot
ggsave(gsub('data/posterior_epidemics.rds',figure_filename('primary_data'),.args[length(.args)]),
       width = 16, height = 12)
fitted_secondary_plot
ggsave(gsub('data/posterior_epidemics.rds',figure_filename('secondary_data'),.args[length(.args)]),
       width = 16, height = 12)

fitted_surv_agg %>%
  select(!observed_primary) %>% 
  filter(imd_quintile %in% c("IMD 1", "IMD 3"), age_grp == '5-11') %>% 
  mutate(imd_quintile = substr(imd_quintile, 5, 5)) %>% 
  pivot_wider(names_from = measure, values_from = observed_secondary) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=interaction(age_grp,imd_quintile), fill=imd_quintile), 
              alpha=0.4) +
  geom_line(aes(date, median, group=interaction(age_grp,imd_quintile), col=imd_quintile), lwd = 0.8) +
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

fitted_surv_agg %>%
  select(!observed_secondary) %>% 
  filter(imd_quintile == 'IMD 1', age_grp == '5-11') %>%
  pivot_wider(names_from = measure, values_from = observed_primary) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=interaction(age_grp,risk_level), fill=risk_level), 
              alpha=0.4) +
  geom_line(aes(date, median, group=interaction(age_grp,risk_level), col=risk_level), lwd = 0.8) +
  geom_point(aes(date, primary_care, group=interaction(age_grp,risk_level), col=risk_level), 
             shape = 1, stroke = 1) +
  facet_grid(age_grp~imd_quintile, scales='free') + theme_bw() +
  theme(text = element_text(size=12)) +
  scale_x_date(breaks = "1 year", labels=date_format("%Y")) +
  labs(y = 'Primary care', x = '', col = 'Clinical risk', fill = 'Clinical risk')

