
#### PLOT TRACE #### 

message('Plotting filtered traces')
traces_filtered <- map(.x = plotting_cols, .f = ~{plot_trace(var=.x, filtered=T)})
map(.x = 1:length(traces_filtered), .f = ~{
  ggsave(filename = gsub('data/mcmc_posteriors.rds',figure_filename(plotting_cols[.x]),.args[length(.args)]), 
         plot = traces_filtered[.x],
         width = 14, height = 7)
})
nrow_tf <- ifelse(saving_vector_str=='111111',6,3)
tf <- patchwork::wrap_plots(traces_filtered, nrow = nrow_tf) 
width_saver <- 4*n_distinct(mcmc_samples_filtered_burned$epidemic)*ceiling(length(tf)/nrow_tf)
height_saver <- 5*nrow_tf
ggsave(filename = gsub('data/mcmc_posteriors.rds',figure_filename('fitted_filtered_traces'),.args[length(.args)]), 
       plot = tf,
       width = width_saver, height = height_saver, 
       limitsize = FALSE)

#### PLOT LOG-LIKELIHOOD #### 

source(file.path('scripts','dummy_mcmc','true_llikelihoods.R'))

message('Plotting log-likelihood')
true_log_likelihood <- data.frame()
for(i in 1:3){
  true_log_likelihood <- rbind(true_log_likelihood,
                               calc_true_llikelihood(i, output_details_file$saving_vector) %>% 
                     mutate(epidemic = i))}
log_likelihood_plot <- plot_trace('logposterior'); suppressWarnings(log_likelihood_plot)
ggsave(gsub('data/mcmc_posteriors.rds',figure_filename('fitted_likelihood'),.args[length(.args)]), 
       width = 12, height = 10)

#### COVERAGE ####

interval_width <- 0.95

coverage_tab <- mcmc_samples_filtered_burned %>% 
  select(!c(job,chain,iteration)) %>% select(!contains('log')) %>% select(!contains('likelihood')) %>% 
  pivot_longer(!epidemic) %>% drop_na() %>% 
  filter(name %in% posterior_cols) %>% 
  group_by(epidemic, name) %>% summarise(lower = quantile(value, (1-interval_width)/2),
                                         upper = quantile(value, 1 - (1-interval_width)/2),
                                         median_posterior = quantile(value, 0.5)) %>% 
  left_join(epid_pars %>% rename(true_value = value) %>% 
            select(epidemic, joining_name, true_value) %>% 
              rename(name = joining_name) %>% unique(), by = c('epidemic','name')) %>% 
  ungroup() %>% 
  mutate(in_interval = ((true_value >= lower) & (true_value <= upper))) %>% drop_na() %>% 
  mutate(epidemic_of_season = suppressWarnings(case_when(substr(name, nchar(name) - 1, nchar(name)) %in% c("_1","_2") ~ 
                                                           as.numeric(substr(name, nchar(name), nchar(name))),
                                                         T ~ 1))) %>% 
  left_join(subtype_seasons, by = c('epidemic','epidemic_of_season')) %>% 
  mutate(subtype = suppressWarnings(case_when(substr(name, nchar(name) - 1, nchar(name)) %in% c("_1","_2") ~ subtype,
                                              T ~ "-"))) %>% 
  mutate(name = gsub('_1|_2','',name), interval = paste0('(',round(lower,4), ', ', round(upper,4),')'),
         median_posterior = round(median_posterior, 4),
         true_value = round(true_value, 4)) %>% 
  select(season, subtype, name, true_value, median_posterior, interval, in_interval) %>% 
  arrange(season, subtype, name) %>% unique()

write_csv(coverage_tab, 
          file = gsub('data/mcmc_posteriors.rds',gsub('.png','.csv',figure_filename('coverage')),.args[length(.args)]))

library('viridis')

coverage_plot_data <- mcmc_samples_filtered_burned %>% 
  select(!c(job,chain,iteration)) %>% select(!contains('log')) %>% select(!contains('likelihood')) %>% 
  pivot_longer(!epidemic) %>% drop_na() %>% 
  filter(name %in% posterior_cols) %>% 
  left_join(epid_pars %>% rename(true_value = value) %>% 
              select(epidemic, joining_name, true_value) %>% 
              rename(name = joining_name) %>% unique(), by = c('epidemic','name')) %>% 
  group_by(epidemic, name, true_value) %>% summarise(n = n(), median = median(value), 
                                      n_over_true = sum(value >= true_value),
                                      n_lesst_true = sum(value < true_value)) %>% 
  ungroup() %>% mutate(perc_cri = case_when(true_value >= median ~ 1 - (2*n_over_true/n),
                                            true_value < median ~ 1 - (2*n_lesst_true/n))) %>% 
  filter(perc_cri != -1) %>% # remove any true values
  mutate(perc_cri = 100*perc_cri, perc_cri_cat = cut(perc_cri, breaks = c(0, 10, 30, 50, 75, 95, 100))) %>% 
  mutate(variable_type = case_when(name %like% 'susceptibility' ~ 'Susceptibility',
                                   name %like% 'transmissibility' ~ 'Transmissibility',
                                   name %like% 'Reff' ~ 'Reff',
                                   name %like% 'imd_spline' ~ 'IMD Spline',
                                   name %like% 'secondary' ~ 'IHR',
                                   name %like% 'primary' ~ 'IGPR'))  

coverage_plot_func <- function(var_type){
  coverage_plot_data %>% filter(variable_type == var_type) %>%
    mutate(name = gsub('_epid', '\nepid', gsub('rate_','rate\n',name))) %>% 
    ggplot() + 
    geom_tile(aes(epidemic, name, fill = perc_cri_cat), show.legend=TRUE) + 
    labs(x = 'Season', y='', fill='') +
    facet_grid(. ~ variable_type) +
    theme_lg() + scale_fill_manual(values = c('#5C0029','#A23E48','#FF3C38','#FF8C42','#FFF275','#6699CC'),
                                   drop = FALSE)
}
  
cov_plots <- map(.x = unique(coverage_plot_data$variable_type),
                 .f = coverage_plot_func)

patchwork::wrap_plots(cov_plots) + plot_layout(guides = 'collect')
ggsave(gsub('data/mcmc_posteriors.rds',figure_filename('coverage'),.args[length(.args)]), 
       width = 16, height = 8)

## PLOT RISK RATIOS ##

if(!output_details_file$risk_ratios_fixed & F){
  
  risk_ratios <- mcmc_samples_filtered_burned %>% 
    select(job, chain, iteration, epidemic, contains('care_rate')) %>% 
    pivot_longer(!c(job, chain, iteration, epidemic)) %>% 
    mutate(setting = case_when(grepl('primary', name) ~ 'primary', grepl('secondary', name) ~ 'secondary'),
           subtype = case_when(grepl('epid_1', name) ~ '1', grepl('epid_2', name) ~ '2'),
           broad_age = case_when(grepl('children', name) ~ 'children', grepl('older_adults', name) ~ 'older_adults', T ~ 'adults'),
           risk = case_when(grepl('high', name) ~ 'high', T ~ 'low')) %>% select(!name) %>% 
    pivot_wider(names_from = risk, values_from = value) %>% 
    mutate(high_over_low = high/low) %>% mutate(subtype_season = paste0(years[epidemic], ' (subtype ', subtype, ')'))
  
  true_ratios <- epid_pars %>% filter(grepl('care_rate', joining_name)) %>%  
    mutate(setting = case_when(grepl('primary', joining_name) ~ 'primary', grepl('secondary', joining_name) ~ 'secondary'),
           subtype = case_when(grepl('epid_1', joining_name) ~ '1', grepl('epid_2', joining_name) ~ '2'),
           broad_age = case_when(grepl('children', joining_name) ~ 'children', grepl('older_adults', joining_name) ~ 'older_adults', T ~ 'adults'),
           risk = case_when(grepl('high', joining_name) ~ 'high', T ~ 'low'), 
           subtype_season = paste0(year, ' (subtype ', subtype, ')')) %>% 
    select(subtype_season, setting, subtype, broad_age, risk, value) %>% 
    pivot_wider(names_from = risk, values_from = value) %>% 
    mutate(true_high_over_low = high/low)
  
  risk_ratios <- risk_ratios %>% 
    left_join(true_ratios %>% select(!c(low,high)), by = c('subtype_season','setting','subtype','broad_age')) %>% 
    filter(!subtype_season == '2025 (subtype 2)')
  
  risk_ratios$broad_age <- factor(risk_ratios$broad_age, levels = c('children','adults','older_adults')) 
  
  risk_ratios %>% 
    ggplot() + 
    geom_line(aes(iteration, high_over_low, color = as.factor(job), group = interaction(job, chain))) + 
    geom_hline(aes(yintercept = true_high_over_low), lty = 2) +
    facet_grid(interaction(broad_age,setting) ~ subtype_season, scales = 'free') + theme_bw() +
    labs(y = 'IGPR or IHR (high risk / low risk)', col = 'job')
  
}

#### PLOT DENSITY #### 
message('Plotting densities')
densities <- map(.x = plotting_cols, .f = plot_density)
nrow_tf <- ifelse(saving_vector_str=='111111',6,3)
patchwork::wrap_plots(densities, nrow = nrow_tf)
ggsave(gsub('data/mcmc_posteriors.rds',figure_filename('fitted_densities'),.args[length(.args)]), width = 30, height = 14)

densities_2 <- map(.x = plotting_cols, .f = plot_density_2)
nrow_tf <- ifelse(saving_vector_str=='111111',6,3)
patchwork::wrap_plots(densities_2, nrow = nrow_tf)
ggsave(gsub('data/mcmc_posteriors.rds',figure_filename('fitted_densities_2'),.args[length(.args)]), width = 30, height = 14)



