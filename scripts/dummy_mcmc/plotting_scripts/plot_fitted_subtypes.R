#### SUBTYPE PROPORTIONS ####

fitted_epidemics_surv %>% 
  group_by(date, subtype, chain_it_id) %>%
  summarise(infections = sum(infections)) %>% 
  group_by(date, subtype) %>% summarise(mean_infections = mean(infections)) %>% 
  ggplot() + 
  geom_bar(aes(date, mean_infections/1e6, fill = subtype),
           position = 'stack', stat = 'identity', width = 7) +
  theme_lg() + scale_fill_manual(values = subtype_colors) + 
  labs(x='',y='Infections (millions)',fill='')
ggsave(gsub('data/posterior_epidemics.rds',figure_filename('subtype_barchart'),.args[length(.args)]),
       width = 16, height = 8)

epids_subtype <- copy(fitted_epidemics_surv)

## sum over subtypes
epids_subtype[, epidemic := NULL]
epids_subtype_agg <- epids_subtype[, .(infections = sum(infections)),
                                         by = .(chain_it_id, date, subtype)]

epids_subtype_agg_w <- dcast(epids_subtype_agg, 
                             chain_it_id + date ~ subtype,
                             value.var = 'infections')

epids_subtype_agg_w[, total := 0]

# replace NA with 0
if('AH1N1' %in% colnames(epids_subtype_agg_w)){
  epids_subtype_agg_w[is.na(AH1N1), AH1N1 := 0]
  epids_subtype_agg_w[, total := total + AH1N1]
}
if('AH3N2' %in% colnames(epids_subtype_agg_w)){
  epids_subtype_agg_w[is.na(AH3N2), AH3N2 := 0]
  epids_subtype_agg_w[, total := total + AH3N2]
}
if('B' %in% colnames(epids_subtype_agg_w)){
  epids_subtype_agg_w[is.na(B), B := 0]
  epids_subtype_agg_w[, total := total + B]
}

epids_subtype_agg_l <- melt(epids_subtype_agg_w,
                            id.vars = c('chain_it_id','date','total'))

epids_subtype_agg_l[, modelled_proportion := value/total]

setnames(epids_subtype_agg_l, 'variable', 'subtype')
epids_subtype_agg_l[, c('total','value','chain_it_id') := NULL]

l95 <- function(vec){quantile(vec, 0.025, na.rm = T)}; u95 <- function(vec){quantile(vec, 0.975, na.rm = T)}

epids_subtype_m <- rbind(
  epids_subtype_agg_l[, lapply(.SD, median), by = c('date','subtype')][, measure := 'median'],
  epids_subtype_agg_l[, lapply(.SD, u95), by = c('date','subtype')][, measure := 'u'],
  epids_subtype_agg_l[, lapply(.SD, l95), by = c('date','subtype')][, measure := 'l'])

epids_subtype_w <- dcast(epids_subtype_m,
                         date + subtype ~ measure, 
                         value.var = 'modelled_proportion')

## true proportions
true_proportions <- surveillance_data_subtype %>% rename(date = date_formatted) %>% 
  select(date, subtype, proportion, season, total_tests) %>% 
  group_by(date, season, total_tests) %>% 
  complete(subtype = unique(surveillance_data_subtype$subtype), fill = list(proportion = 0))

## combine
fitted_and_obs_proportions <- epids_subtype_w %>% 
  left_join(true_proportions, by = c('date','subtype')) 

fitted_and_obs_proportions %>% 
  filter(!is.na(season)) %>%
  ggplot() + 
  geom_ribbon(aes(date, ymin = l, ymax = u, fill = subtype), alpha = 0.3) +
  geom_line(aes(date, median, col = subtype, group = season), lwd = 0.8) +
  geom_line(aes(date, proportion, col = subtype, group = season), lwd = 0.4, lty = 2) +
  geom_point(aes(date, proportion, col = subtype, size = total_tests)) +
  theme_lg() +
  facet_grid(subtype ~ .) +
  scale_size_continuous(range = c(0.2, 4)) + 
  scale_x_date(breaks = "1 month", labels=date_format("%b\n%y")) +
  scale_color_manual(values = subtype_colors, labels = subtype_names) +
  scale_fill_manual(values = subtype_colors, labels = subtype_names) +
  labs(y = 'Proportion of infections (median and 95% CrI)', col = '', fill = '', size = 'Total weekly\nUKHSA tests', x='')

fitted_and_obs_proportions %>% 
  filter(!is.na(season)) %>%
  left_join(epids_subtype_agg %>% group_by(subtype, date) %>% 
              summarise(mean_infections = mean(infections)) %>% 
              group_by(subtype) %>% mutate(max_infections = max(mean_infections)),
            by = c('date','subtype')) %>% 
  ggplot() + 
  geom_bar(aes(date, mean_infections/max_infections), width = 7,
           position = 'stack', stat = 'identity', alpha = 1, fill = 'white') +
  geom_bar(aes(date, mean_infections/max_infections, fill = subtype), width = 7,
           position = 'stack', stat = 'identity', alpha = 0.3) +
  geom_ribbon(aes(date, ymin = l, ymax = u, fill = subtype), alpha = 0.3) +
  geom_line(aes(date, median, col = subtype, group = season), lwd = 0.8) +
  geom_line(aes(date, proportion, col = subtype, group = season), lwd = 0.4, lty = 2) +
  geom_point(aes(date, proportion, col = subtype, size = total_tests)) +
  theme_lg() +
  facet_grid(subtype ~ .) +
  scale_size_continuous(range = c(0.2, 4)) + 
  scale_x_date(breaks = "1 month", labels=date_format("%b\n%y")) +
  scale_color_manual(values = subtype_colors, labels = subtype_names) +
  scale_fill_manual(values = subtype_colors, labels = subtype_names) +
  labs(y = 'Proportion of infections (median and 95% CrI)', col = '', fill = '', size = 'Total weekly\nUKHSA tests', x='')

ggsave(gsub('data/posterior_epidemics.rds',figure_filename('subtype_proportions'),.args[length(.args)]),
       width = 16, height = 8)


