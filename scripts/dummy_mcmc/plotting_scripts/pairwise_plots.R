#### PAIRWISE PLOTS ####

message('Plotting pairwise correlations')
mcmc_samples_filtered_burned[, chain_it_id := paste0(chain, '_', iteration)]

pairs_cols <- c(posterior_cols, 'epidemic', 'chain_it_id')

pairs_data <- if(nrow(mcmc_samples_filtered_burned) >= 10000){
  # only taking 1% of the mcmc_samples_filtered dataset as it takes too long otherwise!
  mcmc_samples_filtered_burned[seq(1, nrow(mcmc_samples_filtered_burned), by = 100), ..pairs_cols]
}else{
  mcmc_samples_filtered_burned[1:nrow(mcmc_samples_filtered_burned), ..pairs_cols]
}

pairs_long <- melt(pairs_data, id.vars = c('epidemic', 'chain_it_id'))
pairs_long[, variable := as.character(variable)]
pairs_long[, epidemic_of_season := as.numeric(substr(variable, nchar(variable), nchar(variable)))]
pairs_long[substr(variable, 1, 3) == 'imd', epidemic_of_season := 1]
add_imd_data <- pairs_long[substr(variable, 1, 3) == 'imd',]
add_imd_data[, epidemic_of_season := 2]
pairs_long <- rbind(pairs_long,
                    add_imd_data)
pairs_long[substr(variable, 1, 3) != 'imd', variable := substr(variable, 1, nchar(variable) - 7)]

pairs_long <- pairs_long[subtype_seasons[subtype_seasons$epidemic %in% unique(pairs_long$epidemic),], on = c('epidemic','epidemic_of_season')]
pairs_long[, subtype_season := paste0(season, ': ', subtype)]
pairs_long[, c('epidemic','epidemic_of_season','subtype','season', 'year') := NULL]

pairs_wide <- dcast(pairs_long, 
                    chain_it_id + subtype_season ~ variable, value.var = 'value')

colnames(pairs_wide) <- gsub('_rate_','_rate\n_', colnames(pairs_wide))
colnames(pairs_wide) <- gsub('_spline_','_spline\n_', colnames(pairs_wide))

pairs_wide[,chain_it_id := NULL]

p_FULL <- ggpairs(pairs_wide, columns = 2:ncol(pairs_wide), aes(color = as.factor(subtype_season), alpha = 0.5))
ggsave(filename = gsub('data/mcmc_posteriors.rds',figure_filename('fitted_pairwise'),.args[length(.args)]),
       plot = p_FULL, width = 40, height = 40)


