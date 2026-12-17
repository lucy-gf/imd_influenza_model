#### COMPARING TWO SCENARIOS ####

#### SETUP ####
suppressMessages(require(ggplot2))
suppressMessages(require(tidyverse))
suppressMessages(require(dplyr))
suppressMessages(require(data.table))
suppressMessages(require(readr))
suppressMessages(require(BayesianTools))
suppressMessages(require(patchwork))
suppressMessages(require(GGally))
suppressMessages(require(parallel))
suppressMessages(require(scales))
options(dplyr.summarise.inform = FALSE) 

source(file.path('scripts/dummy_mcmc/evaluate/evaluation_functions.R'))

#### RUN COMPARISON ####

str_A <- '11111'; str_B <- '11011'; c_meth <- 'imd5'
title <- 'Outcomes averted when all vaccination coverage same as IMD 5'

list_comps <- comparison_func(str_A, str_B, c_meth)

true_comp <- list_comps[[1]] 
post_comp <- list_comps[[2]]

## plot

post_comp_agg <- post_comp %>% ungroup() %>% 
  select(!matrix_row) %>% 
  mutate(averted = value_A - value_B, 
         prop_averted = averted/value_A) %>% 
  group_by(epidemic, subtype, age_grp, imd_quintile, pop, outcome) %>% 
  summarise(median_av = median(averted),
            l_av = quantile(averted, 0.025),
            u_av = quantile(averted, 0.975),
            median_prop_av = median(prop_averted),
            l_prop_av = quantile(prop_averted, 0.025),
            u_prop_av = quantile(prop_averted, 0.975))

# add upper limits (manual as varies by facet/"name")
ylim_df <- data.frame(outcome = c('infections','primary_care','secondary_care'),
                          y = c(35, 4, 2))
ylim_df_prop <- data.frame(outcome = c('infections','primary_care','secondary_care'),
                      y = c(30, 30, 40))

true_comp %>% 
  mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
  ggplot() + 
  geom_bar(aes(age_grp, 1000*(value_A - value_B)/pop, fill = imd_quintile),
           stat = 'identity', position = 'dodge') +
  scale_fill_manual(values = imd_quintile_colors) + 
  geom_hline(data = ylim_df, aes(yintercept = y), alpha = 0) + 
  theme_lg() + facet_grid(outcome ~ subtype_season, scales = 'free') +
  labs(x = 'Age group', y = 'Outcomes averted per 1,000 population', fill = 'IMD') + 
  ggtitle(title)
ggsave(file.path('output','figures','dummy_mcmc','evaluation',paste0('averted_',str_A,'_',str_B,'_',c_meth,'_true.png')),
       width = 22, height = 10)

true_comp %>% 
  mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
  ggplot() + 
  geom_bar(aes(age_grp, 100*(value_A - value_B)/value_A, fill = imd_quintile),
           stat = 'identity', position = 'dodge') +
  scale_fill_manual(values = imd_quintile_colors) + 
  theme_lg() + facet_grid(outcome ~ subtype_season, scales = 'free') +
  geom_hline(data = ylim_df_prop, aes(yintercept = y), alpha = 0) + 
  labs(x = 'Age group', y = 'Percentage of outcomes averted (%)', fill = 'IMD')+ 
  ggtitle(title)
ggsave(file.path('output','figures','dummy_mcmc','evaluation',paste0('averted_prop_',str_A,'_',str_B,'_',c_meth,'_true.png')),
       width = 22, height = 10)

post_comp_agg %>% 
  mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
  ggplot() + 
  geom_bar(aes(age_grp, 1000*median_av/pop, fill = imd_quintile),
           stat = 'identity', position = 'dodge') +
  geom_errorbar(aes(age_grp, ymin = 1000*l_av/pop, ymax = 1000*u_av/pop, group = imd_quintile),
                width = 0.4, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = imd_quintile_colors) + 
  geom_hline(data = ylim_df, aes(yintercept = y), alpha = 0) + 
  theme_lg() + facet_grid(outcome ~ subtype_season, scales = 'free') +
  labs(x = 'Age group', y = 'Outcomes averted per 1,000 population', fill = 'IMD') + 
  ggtitle(title)
ggsave(file.path('output','figures','dummy_mcmc','evaluation',paste0('averted_',str_A,'_',str_B,'_',c_meth,'_post.png')),
       width = 22, height = 10)

post_comp_agg %>% 
  mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
  ggplot() + 
  geom_bar(aes(age_grp, 100*median_prop_av, fill = imd_quintile),
           stat = 'identity', position = 'dodge') +
  geom_errorbar(aes(age_grp, ymin = 100*l_prop_av, ymax = 100*u_prop_av, group = imd_quintile),
                width = 0.4, position = position_dodge(width = 0.9)) +
  scale_fill_manual(values = imd_quintile_colors) + 
  geom_hline(data = ylim_df_prop, aes(yintercept = y), alpha = 0) + 
  theme_lg() + facet_grid(outcome ~ subtype_season, scales = 'free') +
  labs(x = 'Age group', y = 'Percentage of outcomes averted (%)', fill = 'IMD') + 
  ggtitle(title)
ggsave(file.path('output','figures','dummy_mcmc','evaluation',paste0('averted_prop_',str_A,'_',str_B,'_',c_meth,'_post.png')),
       width = 22, height = 10)

post_comp_agg %>% 
  left_join(true_comp, by = c('epidemic','subtype','age_grp','imd_quintile','pop','outcome')) %>% 
  mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
  ggplot() + 
  geom_point(aes(age_grp, 100*(value_A - value_B)/value_A, col = imd_quintile),
             shape = 4, size = 3, position = position_dodge(width = 0.9)) +
  geom_errorbar(aes(age_grp, ymin = 100*l_prop_av, ymax = 100*u_prop_av, group = imd_quintile),
                width = 0.4, position = position_dodge(width = 0.9)) +
  scale_color_manual(values = imd_quintile_colors) + 
  geom_hline(data = ylim_df_prop, aes(yintercept = y), alpha = 0) + 
  theme_lg() + facet_grid(outcome ~ subtype_season, scales = 'free') +
  labs(x = 'Age group', y = 'Percentage of outcomes averted (%)', color = 'IMD') + 
  ggtitle(title)
ggsave(file.path('output','figures','dummy_mcmc','evaluation',paste0('averted_prop_comp_',str_A,'_',str_B,'_',c_meth,'.png')),
       width = 22, height = 10)




