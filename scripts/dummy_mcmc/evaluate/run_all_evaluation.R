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




