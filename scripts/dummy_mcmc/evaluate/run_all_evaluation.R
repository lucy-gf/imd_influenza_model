#### RUNNING ALL EVALUATIONS ####

RUN_TRUE_VALUES <- T
RUN_POSTERIOR_VALUES <- T

#### SET FIXED/UNFIXED ELEMENTS ####

# IMD and age-specific age structure
AGE_STRUCTURE_VARYING <- F 
# proportion of each IMD/age group in clinical risk group
RISK_PROPS_VARYING <- F 
# vaccination coverage in IMD/age/risk group
VACCINE_COV_VARYING <- F 
# per capita contact rates - must be T for now
CONTACT_RATES_VARYING <- T 
# differential rates of healthcare attendance
IMD_SPLINES_VARYING <- F 

#### RUN FOR MEAN VALUES ####

COMPARISON_METHOD <- c('mean','imd')[1] # either aggregate to average or replace with value of one IMD quintile

for(AGE_STRUCTURE_VARYING in c(T, F)){
  for(RISK_PROPS_VARYING in c(T, F)){
    for(VACCINE_COV_VARYING in c(T, F)){
      for(IMD_SPLINES_VARYING in c(T, F)){
        
        source(file.path('scripts','dummy_mcmc','evaluate','evaluation.R'))
        
}}}}

#### RUN FOR COMPARISON TO IMD 5 ####

COMPARISON_METHOD <- 'imd'
BASE_IMD <- 5 # IMD to compare to, probably IMD 3 (median) or IMD 5 (least deprived)

for(AGE_STRUCTURE_VARYING in c(T, F)){
  for(RISK_PROPS_VARYING in c(T, F)){
    for(VACCINE_COV_VARYING in c(T, F)){
      for(IMD_SPLINES_VARYING in c(T, F)){
        
        source(file.path('scripts','dummy_mcmc','evaluate','evaluation.R'))
        
      }}}}

######################################

#### COMPARING TWO SCENARIOS ####

## using true values for now, posteriors to come

scenario_A <- '11111'
scenario_B <- '10111'

data_A <- readRDS(paste0("output/data/evaluation_data_imd5_", scenario_A, ".rds"))[[2]]
data_B <- readRDS(paste0("output/data/evaluation_data_imd5_", scenario_B, ".rds"))[[2]]

# for now:
if(T){
  imd_age_pop_reg <- readRDS(file.path("data", "inputs", "imd_age_pop.rds"))
  age_labels <- unique(imd_age_pop_reg$age_grp)
  nage <- n_distinct(imd_age_pop_reg$age_grp)
  nimd <- n_distinct(imd_age_pop_reg$imd_quintile)
  imd_age_pop <- imd_age_pop_reg %>% 
    group_by(age_grp, imd_quintile) %>% 
    summarise(pop = sum(pop)) ## aggregate
  imd_age_pop$age_grp <- factor(imd_age_pop$age_grp, levels = age_labels)
  imd_age_pop$imd_quintile <- factor(imd_age_pop$imd_quintile)
  imd_age_pop <- imd_age_pop %>% 
    arrange(imd_quintile, age_grp)
  
  data_A <- data_A %>% left_join(imd_age_pop, by = c('age_grp','imd_quintile'))
  data_B <- data_B %>% left_join(imd_age_pop, by = c('age_grp','imd_quintile'))
}

agg_A <- data_A %>% 
  group_by(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop) %>% 
  summarise(infections = sum(infections),
            primary_care = sum(expected_primary),
            secondary_care = sum(expected_secondary)) %>% 
  pivot_longer(!c(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop)) %>% 
  rename(value_A = value)

agg_B <- data_B %>% 
  group_by(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop) %>% 
  summarise(infections = sum(infections),
            primary_care = sum(expected_primary),
            secondary_care = sum(expected_secondary)) %>% 
  pivot_longer(!c(matrix_row, epidemic, subtype, age_grp, imd_quintile, pop)) %>% 
  rename(value_B = value)

comp <- agg_A %>% left_join(agg_B, by = colnames(agg_B)[colnames(agg_B) != 'value_B'])

comp %>% 
  mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
  ggplot() + 
  geom_bar(aes(age_grp, 1000*(value_A - value_B)/pop, fill = imd_quintile),
           stat = 'identity', position = 'dodge') +
  scale_fill_manual(values = imd_quintile_colors) + 
  theme_lg() + facet_grid(name ~ subtype_season, scales = 'free') +
  labs(x = 'Age group', y = 'Outcomes averted per 1,000 population', fill = 'IMD')

comp %>% 
  mutate(subtype_season = paste0(years[epidemic], ', ', subtype)) %>% 
  ggplot() + 
  geom_bar(aes(age_grp, 100*(value_A - value_B)/value_A, fill = imd_quintile),
           stat = 'identity', position = 'dodge') +
  scale_fill_manual(values = imd_quintile_colors) + 
  theme_lg() + facet_grid(name ~ subtype_season, scales = 'free') +
  labs(x = 'Age group', y = 'Percentage of outcomes averted (%)', fill = 'IMD')


