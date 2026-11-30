#### FORMAT EPIDEMICS ####

## add in start_date
rle_yr <- rle(fitted_epidemics_rbind$year)
dates_vec <- c()
for(yr in 1:length(rle_yr$values)){
  dates_vec <- c(
    dates_vec,
    rep(as.Date(paste0('01-09-', rle_yr$values[yr]), format = '%d-%m-%Y'), rle_yr$lengths[yr]) + 
      fitted_epidemics_rbind[year == rle_yr$values[yr]]$t
  )
}

fitted_epidemics_rbind[, date := dates_vec] ## add date

## OPTIONAL:
## weekly attack rate by risk group for each bootstrap 
if(F){
  ar_vars <- c('age_grp','imd_quintile','risk_level')
  
  fitted_epidemics_rbind %>% 
    group_by(chain_it_id, date, !!!syms(ar_vars)) %>% 
    summarise(infections = sum(infections)) %>% 
    left_join(vaccinated_data %>% select(!!!syms(ar_vars), pop) %>% unique() %>% 
                mutate(imd_quintile = factor(imd_quintile)),
              by = ar_vars) %>% 
    group_by(chain_it_id, date, risk_level, age_grp, imd_quintile) %>% summarise(infections = sum(infections),
                                                                                 pop = sum(pop)) %>% 
    mutate(attack_rate = 100000*infections/pop) %>% select(!c(infections,pop)) %>% 
    pivot_wider(names_from = risk_level, values_from = attack_rate) %>% 
    mutate(imd_quintile = paste0('IMD ', imd_quintile)) %>% 
    ggplot() + 
    geom_hline(yintercept = 1, lty = 2, col = 2) + 
    geom_line(aes(date, high/low, group = chain_it_id), alpha = 0.1) +
    facet_grid(age_grp ~ imd_quintile, scales = 'free') + 
    ylim(c(0.99, 1.01)) + ylab('Attack rate (high risk / low risk)') + 
    theme_bw() 
  
  fitted_epidemics_rbind %>% 
    group_by(chain_it_id, date, !!!syms(ar_vars)) %>% 
    summarise(infections = sum(infections)) %>% 
    left_join(vaccinated_data %>% select(!!!syms(ar_vars), pop) %>% unique() %>% 
                mutate(imd_quintile = factor(imd_quintile)),
              by = ar_vars) %>% 
    group_by(chain_it_id, date, risk_level, age_grp) %>% summarise(infections = sum(infections),
                                                                   pop = sum(pop)) %>% 
    mutate(attack_rate = 100000*infections/pop) %>% select(!c(infections,pop)) %>% 
    pivot_wider(names_from = risk_level, values_from = attack_rate) %>% 
    ggplot() + 
    geom_point(aes(date, high/low, group = chain_it_id), alpha = 0.1) + 
    geom_hline(yintercept = 1, lty = 2, col = 2) + 
    facet_wrap(age_grp ~ ., scales = 'fixed') + ylab('Attack rate (high risk / low risk)') + 
    theme_bw() 
  
  fitted_epidemics_rbind %>% 
    group_by(chain_it_id, date, !!!syms(ar_vars)) %>% 
    summarise(infections = sum(infections)) %>% 
    left_join(vaccinated_data %>% select(!!!syms(ar_vars), pop) %>% unique() %>% 
                mutate(imd_quintile = factor(imd_quintile)),
              by = ar_vars) %>% 
    left_join(data.frame(age_grp = unique(fitted_epidemics_rbind$age_grp), 
                         broad_age = fcn_assign_ages('children','adult','older_adults',
                                                     unique(fitted_epidemics_rbind$age_grp))), by = 'age_grp') %>% 
    group_by(chain_it_id, date, risk_level, broad_age) %>% summarise(infections = sum(infections),
                                                                     pop = sum(pop)) %>% 
    mutate(attack_rate = 100000*infections/pop) %>% select(!c(infections,pop)) %>% 
    pivot_wider(names_from = risk_level, values_from = attack_rate) %>% 
    ggplot() + 
    geom_point(aes(date, high/low, group = chain_it_id), alpha = 0.1) + 
    geom_hline(yintercept = 1, lty = 2, col = 2) + 
    facet_grid(broad_age ~ .) + ylab('Attack rate (high risk / low risk)') + 
    theme_bw() 
}

# aggregate week - turn all weeks into mondays
weeks_to_monday <- data.table(date = unique(fitted_epidemics_rbind$date))
weeks_to_monday[, date_m := last_monday(date)]
fitted_epidemics_rbind <- fitted_epidemics_rbind[weeks_to_monday, on = 'date'][,date := NULL]
setnames(fitted_epidemics_rbind,'date_m','date')

fitted_epidemics_agg <- fitted_epidemics_rbind[, .(infections = ceiling(sum(infections))),
                                         by = .(date, epidemic, chain_it_id, age_grp, imd_quintile, risk_level,
                                                subtype, vaccinated)]

fitted_epidemics_surv <- copy(fitted_epidemics_agg) ## copy for surveillance data

## sum over subtypes
fitted_epidemics_agg[, c('vaccinated', 'epidemic') := NULL]
fitted_epidemics_agg <- fitted_epidemics_rbind[, .(infections = sum(infections)),
                                         by = .(chain_it_id, date, age_grp, imd_quintile, risk_level)]
fitted_epidemics_agg[, chain_it_id := NULL]

#### SAVE EPIDEMICS ####
write_rds(fitted_epidemics_agg, .args[length(.args)])

#### PLOT EPIDEMICS ####

fitted_epidemics_agg_m <- rbind(
  fitted_epidemics_agg[, lapply(.SD, median), by = c('date', 'age_grp', 'imd_quintile', 'risk_level')][, measure := 'median'],
  fitted_epidemics_agg[, lapply(.SD, max), by = c('date', 'age_grp', 'imd_quintile', 'risk_level')][, measure := 'u'],
  fitted_epidemics_agg[, lapply(.SD, min), by = c('date', 'age_grp', 'imd_quintile', 'risk_level')][, measure := 'l'])

fitted_epidemics_agg_l <- dcast(fitted_epidemics_agg_m, 
                                date + age_grp + imd_quintile + risk_level ~ measure,
                                value.var = 'infections')

## true infections
true_infections <- rbindlist(true_infections_list)[, date := start_date + t][, c('date','age_grp','imd_quintile','infections','risk_level')]
true_infections <- true_infections[, lapply(.SD, sum), by = c('date','age_grp','imd_quintile','risk_level')]

## make weekly
true_infections <- true_infections[, date := last_monday(date)][, lapply(.SD, sum), by = c('date','age_grp','imd_quintile','risk_level')]

## combine
fitted_and_obs <- fitted_epidemics_agg_l %>% 
  left_join(true_infections, by = c('date','age_grp','imd_quintile','risk_level')) 

