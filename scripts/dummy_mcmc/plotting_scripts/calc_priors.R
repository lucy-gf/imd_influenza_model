#### CALCULATE PRIOR DISTRIBUTIONS #### 

subtype_parameter_names <- c('transmissibility',
                             'children_susceptibility','adults_susceptibility','older_adults_susceptibility',
                             'init_infected',
                             'primary_care_rate_children_low','primary_care_rate_adults_low','primary_care_rate_older_adults_low',
                             'primary_care_rate_children_high','primary_care_rate_adults_high','primary_care_rate_older_adults_high',
                             'secondary_care_rate_children_low','secondary_care_rate_adults_low','secondary_care_rate_older_adults_low',
                             'secondary_care_rate_children_high','secondary_care_rate_adults_high','secondary_care_rate_older_adults_high')
imd_spline_names <- c('imd_spline_primary_1','imd_spline_primary_2','imd_spline_secondary_1','imd_spline_secondary_2')

# if risk ratios are fixed, only 3 parameters to fit for each
RISK_RATIOS_FIXED <- output_details_file$risk_ratios_fixed
N_IGPR_VARS <- N_IHR_VARS <- ifelse(RISK_RATIOS_FIXED, 3, 6)
if(RISK_RATIOS_FIXED){
  subtype_parameter_names <- subtype_parameter_names[!grepl('_high', subtype_parameter_names)]
}

names <- c(subtype_parameter_names, imd_spline_names)
parameters_to_fit <- rep(T, length(names))
names(parameters_to_fit) <- names

vaccinated_data_seasonal <- known_pars$vaccinated_data
vaccinated_data_seasonal$age_grp <- factor(vaccinated_data_seasonal$age_grp, levels = age_labels)
vaccinated_data_seasonal <- vaccinated_data_seasonal %>% 
  # filter(start_of_season == year_i) %>%  # TODO Make year-specific 
  arrange(start_of_season, subtype, desc(risk_level), imd_quintile, age_grp)
vaccinated_data_seasonal_no_rep <- vaccinated_data_seasonal %>% 
  filter(subtype == vaccinated_data_seasonal$subtype[1])

## should be ordered by IMD then age
if(vaccinated_data_seasonal$imd_quintile[2] != 1){warning('vaccinated_data_seasonal in wrong order')}
if(vaccinated_data_seasonal$age_grp[2] != age_labels[2]){warning('vaccinated_data_seasonal in wrong order')}

demography <- vaccinated_data_seasonal_no_rep %>% 
  mutate(population = pop) %>% 
  select(age_grp, imd_quintile, risk_level, population, risk_proportion) %>% 
  arrange(desc(risk_level), imd_quintile, age_grp)

imd_age_pop_reg <- readRDS(file.path("data", "inputs", "imd_age_pop.rds"))
age_labels <- unique(imd_age_pop_reg$age_grp)
imd_age_pop <- imd_age_pop_reg %>% 
  group_by(age_grp, imd_quintile) %>% 
  summarise(pop = sum(pop))
imd_age_pop$age_grp <- factor(imd_age_pop$age_grp, levels = age_labels)
imd_age_pop <- imd_age_pop %>% 
  arrange(imd_quintile, age_grp)

est_attack_rate <- 0.15
est_health_ratios <- surveillance_data %>% 
  left_join(known_pars$proportion_observed,
            by = c('age_grp','imd_quintile','risk_level')) %>% 
  group_by(index) %>% 
  summarise(primary = sum(primary_care/OS_COVERAGE),
            secondary = sum(secondary_care/OS_COVERAGE)) %>% 
  mutate(pop = sum(imd_age_pop$pop)) %>% 
  group_by(index) %>% 
  summarise(prim = sum(primary/(pop*est_attack_rate)),
            sec = sum(secondary/(pop*est_attack_rate)))

## RUN FUNCTION

priors_d <- make_priors()

