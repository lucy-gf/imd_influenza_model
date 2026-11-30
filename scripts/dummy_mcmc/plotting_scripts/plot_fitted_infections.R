#### PLOT FITTED EPIDEMICS #### 

fitted_and_obs %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=interaction(imd_quintile,risk_level), fill=imd_quintile), alpha=0.4) +
  geom_line(aes(date, median, group=interaction(imd_quintile,risk_level), col=imd_quintile, lty = risk_level)) +
  geom_point(aes(date, infections, group=interaction(imd_quintile,risk_level), col=imd_quintile)) +
  facet_wrap(age_grp~., scales='free') + theme_bw() +
  scale_linetype_manual(values = c(2,1)) + 
  scale_color_manual(values = imd_quintile_colors) +
  scale_fill_manual(values = imd_quintile_colors)
ggsave(gsub('data/posterior_epidemics.rds',figure_filename('posterior_epidemics'),.args[length(.args)]),
       width = 30, height = 20)

fitted_and_obs %>% filter(imd_quintile %in% c(1,3), age_grp=='5-11') %>% 
  mutate(risk_level = paste0(risk_level, ' risk')) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=imd_quintile, fill=as.factor(imd_quintile)), alpha=0.4) +
  geom_line(aes(date, median, group=imd_quintile, col=as.factor(imd_quintile)), lwd = 0.8) +
  geom_point(aes(date, infections, group=imd_quintile, col=as.factor(imd_quintile)), size = 2) +
  geom_point(aes(date, infections, group=imd_quintile), size = 0.5, col = 'white') +
  facet_grid(age_grp~imd_quintile, scales='free') + theme_bw() +
  scale_color_manual(values = imd_quintile_colors) +
  scale_fill_manual(values = imd_quintile_colors) +
  facet_grid(risk_level ~ age_grp, scales = 'free') +
  theme(legend.position = 'none',
        text = element_text(size=14)) +
  labs(y = 'infections')
ggsave(gsub('data/posterior_epidemics.rds',figure_filename('kid_example_infections'),.args[length(.args)]),
       width = 12, height = 10)

fitted_and_obs %>% 
  mutate(imd_quintile := paste0('IMD ', imd_quintile)) %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=risk_level, fill=age_grp), alpha=0.4) +
  geom_line(aes(date, median, group=risk_level, col=age_grp, lty = risk_level)) +
  geom_point(aes(date, infections, group=risk_level, col=age_grp), shape = 1, alpha = 0.6) +
  facet_grid(age_grp~imd_quintile, scales='free') + theme_bw() +
  scale_color_manual(values = age_colors) +
  scale_linetype_manual(values = c(2,1)) +
  scale_fill_manual(values = age_colors) +
  theme(legend.position = 'none',
        text = element_text(size=14)) +
  labs(y = 'infections')

fitted_and_obs %>% 
  mutate(imd_quintile := paste0('IMD ', imd_quintile)) %>% 
  filter(imd_quintile == 'IMD 1', age_grp == '5-11') %>% 
  ggplot() + 
  geom_ribbon(aes(date, ymin=l, ymax=u, group=interaction(age_grp,risk_level), fill=risk_level), 
              alpha=0.4) +
  geom_line(aes(date, median, group=interaction(age_grp,risk_level), col=risk_level), lwd = 0.8) +
  geom_point(aes(date, infections, group=interaction(age_grp,risk_level), col=risk_level), 
             shape = 1, stroke = 1) +
  facet_grid(age_grp~imd_quintile, scales='free') + theme_bw() +
  theme(text = element_text(size=12)) +
  scale_x_date(breaks = "1 year", labels=date_format("%Y")) +
  labs(y = 'Infections (originally unobserved)', x = '', col = 'Clinical risk', fill = 'Clinical risk')

## CRUDE ATTACK RATE ESTIMATES
## (doing sum of median instead of median of sum, for ease of calculation (preliminary))
fitted_and_obs %>% group_by(age_grp, imd_quintile) %>% 
  summarise(med = sum(median)/length(years), 
            l = sum(l)/length(years),
            u = sum(u)/length(years),
            inf = sum(infections/length(years))) %>% 
  left_join(imd_age_pop %>% mutate(imd_quintile=as.character(imd_quintile)), 
            by = c('age_grp', 'imd_quintile')) %>% 
  ggplot() + 
  geom_bar(aes(x=age_grp, y=med/pop, fill=imd_quintile),
           stat='identity',position='dodge') +
  geom_errorbar(aes(x=age_grp, ymin=l/pop, ymax=u/pop, group=imd_quintile),
                position = position_dodge(width = 0.9), width=0.4, alpha=0.7) +
  theme_bw() + scale_fill_manual(values = imd_quintile_colors) +
  labs(x='', fill='IMD quintile', y='Attack rate')

