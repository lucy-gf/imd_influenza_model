## TURN DUMMY INFECTIONS INTO SURVEILLANCE DATA ##

#### SETUP ####
suppressMessages(require(ggplot2))
suppressMessages(require(tidyverse))
suppressMessages(require(dplyr))
suppressMessages(require(data.table))
suppressMessages(require(readr))
suppressMessages(require(scales))
options(dplyr.summarise.inform = FALSE) 

.args <- if (interactive()) c(
  file.path("data", "dummy_data", "dummy_infections.rds"),
  file.path("data", "dummy_data", "known_parameters.rds"),
  file.path("data", "dummy_data", "unknown_parameters.rds"),
  file.path("data", "inputs", "subtype_years.rds"),
  file.path("data", "dummy_data", "dummy_surveillance.rds")
) else commandArgs(trailingOnly = TRUE)

source(file.path('scripts','setup','base_functions.R'))
source(file.path('scripts','setup','colors.R'))
source(file.path('scripts','seir_model.R'))

set.seed(60)

#### LOAD DATA ####

infections <- readRDS(.args[1])

## KNOWN PARAMETERS
known_pars <- readRDS(.args[2])
years <- known_pars$years

age_labels <- unique(known_pars$proportion_observed$age_grp)
broad_ages <- data.table(
  age_grp = age_labels,
  broad_age = fcn_assign_ages('children','adult','older_adult',
                              age_labels)
)

vaccinated_data <- known_pars$vaccinated_data

opensafely_coverage <- known_pars$proportion_observed

## UNKNOWN PARAMETERS
unknown_pars <- readRDS(.args[3])

## Add simulated UKHSA subtype testing data
## EXISTING UKHSA DATA
subtype_seasons <- readRDS(.args[4])
simulated_subtype_seasons <- data.table()

#### SAMPLE SURVEILLANCE DATA ####

# could either sample binom or poisson
# (fitting uses poisson so choosing that)
sampling_distribution <- c('BINOM','POISSON')[2]

full_df <- data.frame()

for(k in 1:length(infections)){
  
  if(k==1){cat('Subtype-season: ')}
  
  SS_i <- names(infections)[k]
  year_i <- as.numeric(substr(SS_i, 1, 4))
  season_i <- paste0(year_i, '/', year_i + 1 - 2000)
  subtype_i <- gsub(year_i, '', gsub(' |\\(|\\)', '', SS_i))
  
  cat(SS_i, ', ', sep = '')
  
  ## care rates may or may not be subtype-specific
  care_rates <- unknown_pars$care_rates
  cate_rates_vec <- c('age_grp','imd_quintile','risk_level','year')
  if('subtype' %in% colnames(care_rates)){cate_rates_vec <- c(cate_rates_vec, 'subtype')}
  
  ## merge with coverage rates and attendance rates
  infections_df <- infections[[k]] %>% 
    mutate(imd_quintile = as.numeric(imd_quintile),
           year = year(start_date)) %>% 
    left_join(known_pars$vaccinated_data %>% 
                filter(start_of_season == year_i, subtype == subtype_i) %>% 
                select(age_grp, imd_quintile, risk_level, VE_INF, VE_HOSP),
              by = c('age_grp','imd_quintile','risk_level')) %>% 
    left_join(care_rates, by = cate_rates_vec) %>% 
    left_join(opensafely_coverage, by = c('age_grp','imd_quintile','risk_level')) %>% 
    mutate(observed_infections = round(OS_COVERAGE*infections)) 
  ## round to nearest integer, when considering only infections in OpenSAFELY population
  
  #### SAMPLE SECONDARY CARE ####
  # (doing first as then can aggregate by vacc status for primary care sampling)
  
  # scale hosp_rate by (1 - VE_HOSP)(1 - VE_INF) for VE against hospitalisation
  infections_df <- infections_df %>% 
    mutate(
      ve_hosp_multiplier = case_when(
        !vaccinated ~ 1,
        vaccinated ~ (1 - VE_HOSP)/(1 - VE_INF)
      ),
      # if VE_HOSP < VE_INF, assume no protection against hospitalisation
      ve_hosp_multiplier = case_when(
        ve_hosp_multiplier > 1 ~ 1,
        T ~ ve_hosp_multiplier
      ),
      hosp_rate = case_when(
        !vaccinated ~ hosp_rate,
        vaccinated ~ ve_hosp_multiplier*hosp_rate
      )
    ) 
  # cat('VE HOSP MULTIPLIERS:', round(unique(infections_df$ve_hosp_multiplier), 3),'\n')
  
  secondary_care <- c()
  for(i in 1:nrow(infections_df)){
    if(infections_df$observed_infections[i] < 1){
      secondary_care <- c(secondary_care, 0)
    }else{
      prob_i <- (infections_df$hosp_rate[i])
      if(prob_i <= 0){prob_i <- 1e-10}
      sec_i <- if(sampling_distribution == "BINOM"){
        rbinom(size = infections_df$observed_infections[i], n = 1,
               prob = prob_i)
      }else{
        if(sampling_distribution == "POISSON"){
          rpois(n = 1, lambda = infections_df$observed_infections[i]*prob_i)
        }
      }
       
      secondary_care <- c(secondary_care, sec_i)
    }
  }
  
  infections_df$secondary_care <- secondary_care
  
  ## aggregate over vaccination status 
  infections_df <- infections_df %>% 
    summarise(.by = c(t, age_grp, imd_quintile, risk_level, pop, start_date, 
                      gp_rate, OS_COVERAGE),
              infections = sum(infections),
              observed_infections = sum(observed_infections),
              secondary_care = sum(secondary_care))
  
  #### SAMPLE PRIMARY CARE ####
  
  primary_care <- c()
  for(i in 1:nrow(infections_df)){
    if(infections_df$observed_infections[i] < 1){
      primary_care <- c(primary_care, 0)
    }else{
      prob_i <- (infections_df$gp_rate[i])
      if(prob_i <= 0){prob_i <- 1e-10}
      prc_i <- if(sampling_distribution == "BINOM"){
        rbinom(size = infections_df$observed_infections[i], n = 1,
               prob = prob_i)
      }else{
        if(sampling_distribution == "POISSON"){
          rpois(n = 1, lambda = infections_df$observed_infections[i]*prob_i)
        }
      }
      prc_i <- rbinom(size = infections_df$observed_infections[i], n = 1,
                      prob = prob_i)
      primary_care <- c(primary_care, prc_i)
    }
  }
  
  infections_df$primary_care <- primary_care
  
  #### MAKE INTO TIME SERIES ####
  
  infections_df <- infections_df %>% 
    mutate(date = start_date + t)
  
  #### ADD REPORTING DELAYS ####
  key_vars <- c('date', 'age_grp', 'imd_quintile', 'risk_level', 'pop')
  key_vars_no_date <- key_vars[key_vars != 'date']
  
  infections_df <- infections_df %>% 
    group_by(!!!syms(key_vars_no_date)) %>% 
    mutate(primary_care = shift(primary_care, n = 7*known_pars$primary_care_delay, fill = 0),
           secondary_care = shift(secondary_care, n = 7*known_pars$secondary_care_delay, fill = 0))
  
  #### SELECT KEY VARIABLES ####
  
  infections_filtered <- infections_df %>% 
    select(!!!syms(key_vars), infections, observed_infections, primary_care, secondary_care) %>% 
    mutate(season = paste0(year_i, '-', year_i + 1))
  
  full_df <- rbind(full_df,
                   infections_filtered)
  
  ## simulated flu test data
  subtype_seasons_i <- subtype_seasons %>% filter(season == season_i, subtype == subtype_i) %>% 
    select(season, date_formatted, week, total_tests, total_flu, subtype, value)
  
  national_population <- sum(known_pars$vaccinated_data[start_of_season == year_i & subtype == subtype_i,]$pop)
  if(national_population < 50e6 | national_population > 70e6){stop('National population count wrong!')}
  
  subtype_seasons_i <- subtype_seasons_i %>% 
    left_join(infections[[k]] %>% 
                mutate(date_formatted = last_monday(start_date + t)) %>% 
                group_by(date_formatted) %>% 
                summarise(infections = sum(infections)) %>% 
                mutate(total_population = national_population) %>% 
                mutate(new_weekly_infections = infections/total_population) %>% 
                mutate(proportion_infected = new_weekly_infections*known_pars$epid_periods[2]/7) %>% 
                select(date_formatted, proportion_infected), by = 'date_formatted')
  
  simulated_subtype_seasons <- rbind(simulated_subtype_seasons,
                                     subtype_seasons_i)
  
}

season_df <- full_df %>% ungroup() %>% select(season) %>% unique() %>% mutate(index = 1:n())

full_df_agg <- full_df %>% 
  group_by(!!!syms(key_vars), season) %>% 
  summarise(infections = sum(infections),
            observed_infections = sum(observed_infections),
            primary_care = sum(primary_care), 
            secondary_care = sum(secondary_care)) %>% ungroup() %>% 
  left_join(season_df, by = 'season')

full_df_agg %>% mutate(date = last_monday(date)) %>% 
  group_by(date, imd_quintile) %>%
  summarise(primary_care = sum(primary_care),
            secondary_care = sum(secondary_care)) %>% 
  pivot_longer(c(primary_care,secondary_care)) %>% 
  ggplot() +
  geom_line(aes(date, value, col = as.factor(imd_quintile), group = imd_quintile)) +
  geom_point(aes(date, value, col = as.factor(imd_quintile), group = imd_quintile, shape = name)) +
  scale_shape_manual(values = c(1,2)) + 
  theme_bw() + labs(color='IMD') + facet_grid(name ~ imd_quintile, scales = 'free') + 
  scale_color_manual(values = imd_quintile_colors) +
  scale_x_date(breaks = "1 year", labels=date_format("%Y"))

## print outcomes

cat('Outcomes per season:\n')

full_df_agg %>% group_by(season) %>%
  summarise(infections = sum(infections),
            observed_infections = sum(observed_infections),
            proportion_observed = paste0(round(100*sum(observed_infections)/sum(infections), 2), '%'),
            primary_care = sum(primary_care),
            secondary_care = sum(secondary_care)) 

#### SAVE DATA ####

# actual surveillance data won't include infections, and will only be weekly
extra_dates <- rbind(
  data.frame(
    date = seq.Date(from = as.Date(paste0('01-01-',years[1]), format = '%d-%m-%Y') + 7,
            to = max(full_df_agg[full_df_agg$index == 1,]$date), by = 1), index = 1),
  data.frame(
    date = seq.Date(from = max(full_df_agg[full_df_agg$index == 1,]$date) + 7,
             to = max(full_df_agg[full_df_agg$index == 2,]$date), by = 1), index = 2),
  data.frame(
    date = seq.Date(from = max(full_df_agg[full_df_agg$index == 2,]$date) + 7,
             to = max(full_df_agg[full_df_agg$index == 3,]$date), by = 1), index = 3))

surveillance_data <- cross_join(extra_dates, full_df_agg %>% 
                                  select(age_grp, imd_quintile, risk_level) %>% 
                                  unique()) %>% 
  left_join(full_df_agg %>% 
              select(age_grp, imd_quintile, risk_level, date, index, primary_care, secondary_care),
            by = c('index', 'date', 'age_grp', 'imd_quintile', 'risk_level')) %>% 
  mutate(primary_care = case_when(is.na(primary_care) ~ 0, T ~ primary_care),
         secondary_care = case_when(is.na(secondary_care) ~ 0, T ~ secondary_care)) %>% 
  mutate(week_start = last_monday(date)) %>% 
  group_by(week_start, age_grp, imd_quintile, index, risk_level) %>% 
  summarise(primary_care = sum(primary_care),
            secondary_care = sum(secondary_care))

surveillance_data %>% 
  ggplot() +
  geom_line(aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
  geom_line(aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile),lty=2) +
  theme_bw() + labs(color='IMD') + facet_grid(risk_level ~ age_grp, scales = 'free') +
  scale_color_manual(values = imd_quintile_colors)

sd_plot <- surveillance_data %>% 
  left_join(vaccinated_data %>% select(start_of_season, age_grp, imd_quintile, risk_level, pop) %>% 
              rename(index = start_of_season) %>% mutate(index = index - years[1] + 1) %>% unique(),
            by = c('age_grp','imd_quintile','risk_level','index')) %>% 
  left_join(opensafely_coverage,
            by = c('age_grp','imd_quintile','risk_level')) %>% 
  mutate(pop = pop*OS_COVERAGE) %>% select(!OS_COVERAGE) %>% 
  left_join(broad_ages, by = 'age_grp') %>% 
  mutate(age_grp = case_when( ## aggregate adult cases
    broad_age == 'adult' ~ '18-64',
    T ~ age_grp)) %>% 
  group_by(week_start, age_grp, imd_quintile) %>% 
  summarise(primary_care = sum(primary_care),
            secondary_care = sum(secondary_care), 
            pop = sum(pop)) %>% 
  mutate(primary_care = 100000*primary_care/pop,
         secondary_care = 100000*secondary_care/pop)

sd_plot$age_grp <- factor(sd_plot$age_grp,
                          levels = c('0-4','5-11','12-17','18-64','65-74','75-84','85+'))

sd_plot %>% 
  ggplot() +
  geom_line(aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
  geom_point(data = sd_plot %>% filter(primary_care > 0),
             aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile),
             alpha = 0.3) +
  geom_point(data = sd_plot %>% filter(primary_care > 0),
             aes(week_start, primary_care, col = as.factor(imd_quintile), group = imd_quintile),
             alpha = 1, shape = 1) +
  theme_bw() + labs(color='IMD') + facet_wrap(. ~ age_grp, scales = 'free') +
  scale_color_manual(values = imd_quintile_colors) +
  labs(y = 'Primary care attendance per 100,000', x='')
ggsave(file.path('output/figures/dummy_infections/dummy_primary_care.png'), width = 16, height = 8)

sd_plot %>% 
  ggplot() +
  geom_line(aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile)) +
  geom_point(data = sd_plot %>% filter(secondary_care > 0),
             aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile),
             alpha = 0.3) +
  geom_point(data = sd_plot %>% filter(secondary_care > 0),
             aes(week_start, secondary_care, col = as.factor(imd_quintile), group = imd_quintile),
             alpha = 1, shape = 1) +
  theme_bw() + labs(color='IMD') + facet_wrap(. ~ age_grp, scales = 'free') +
  scale_color_manual(values = imd_quintile_colors) +
  labs(y = 'Hospital attendance per 100,000', x='')
ggsave(file.path('output/figures/dummy_infections/dummy_secondary_care.png'), width = 16, height = 8)

base3 <- sd_plot %>% filter(imd_quintile == 3) %>% mutate(prim_base = primary_care/pop,
                                                          sec_base = secondary_care/pop) %>% 
  select(week_start, age_grp, prim_base, sec_base)

sd_plot %>% 
  left_join(base3, by = c('week_start', 'age_grp')) %>% 
  mutate(prim_ratio = (primary_care/pop)/prim_base,
         sec_ratio = (secondary_care/pop)/sec_base,
         yr1 = year(week_start - 7*26),
         season = paste0(yr1, '-', yr1 + 1)) %>% 
  filter(imd_quintile != 3) %>% ungroup() %>% 
  select(season, age_grp, imd_quintile, prim_ratio, sec_ratio) %>% 
  pivot_longer(!c(season, age_grp, imd_quintile)) %>% drop_na() %>% filter(value != Inf) %>% 
  summarise(m = median(value),
            l = quantile(value, 0.25),
            u = quantile(value, 0.95), 
            .by = c(season, age_grp, imd_quintile, name)) %>% 
  ggplot() +
  geom_hline(yintercept = 1, lty = 2, alpha = 0.4) +
  geom_point(aes(season, m, col = as.factor(imd_quintile), shape = name, 
                 group = interaction(season, imd_quintile, name)),
             position = position_dodge(width = 0.6), size = 3) +
  geom_errorbar(aes(season, ymin=l, ymax=u, col = as.factor(imd_quintile), 
                 group = interaction(season, imd_quintile, name)),
             position = position_dodge(width = 0.6)) +
  theme_bw() + facet_wrap(. ~ age_grp, scales = 'free') +
  ylim(c(0,NA)) +
  scale_color_manual(values = imd_quintile_colors) +
  labs(y = 'Relative healthcare attendance rates', x='', col = 'IMD')
ggsave(file.path('output/figures/dummy_infections/healthcare_ratios.png'), width = 16, height = 8)

#### SIMULATED TESTING DATA ###

simulated_subtype_seasons_formatted <- data.table(simulated_subtype_seasons %>% 
  mutate(proportion_infected = case_when(is.na(proportion_infected) ~ 0, T ~ proportion_infected),
         new_tests = 0))

for(date_index in unique(simulated_subtype_seasons_formatted$date_formatted)){
  
  data <- simulated_subtype_seasons_formatted[date_formatted == date_index][,
    proportion_of_proportion_infected := proportion_infected/sum(proportion_infected)]
  
  if(sum(data$proportion_infected) > 0){
    
    new_tests_1 <- rbinom(
      n = 1, 
      size = unique(data$total_flu),
      p = data$proportion_of_proportion_infected[1]
    )
    
    if(nrow(data) == 1){
      simulated_subtype_seasons_formatted[date_formatted == date_index, 
                                          new_tests := new_tests_1]
    }
    if(nrow(data) == 2){
      new_tests_2 <- unique(data$total_flu) - new_tests_1
      
      simulated_subtype_seasons_formatted[date_formatted == date_index, 
                                          new_tests := c(new_tests_1, new_tests_2)]
    }
    
  }
  
}

simulated_subtype_seasons_formatted %>% 
  ggplot() +
  geom_line(aes(date_formatted, new_tests, col = subtype)) + 
  geom_line(aes(date_formatted, value, col = subtype), lty = 2) + 
  theme_bw()

saving_simulated_subtype_data <- simulated_subtype_seasons_formatted %>% 
  select(season, date_formatted, week, total_tests, total_flu, subtype, new_tests) %>% 
  rename(value = new_tests) %>% 
  mutate(proportion = value/total_flu)
  
## save data 

surveillance_data <- list(surveillance_data,
                          saving_simulated_subtype_data)

write_rds(surveillance_data, .args[5])

