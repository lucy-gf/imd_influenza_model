#### GET MCMC SAMPLES #### 

get_samples <- function(i){
  samp <- getSample(mcmc_samples_list[[i]],coda=T,parametersOnly=F)
  chain_list <- lapply(seq_along(samp), function(i) {
    cbind(as.matrix(samp[[i]]), chain = i, iteration = 1:nrow(as.matrix(samp[[i]])))
  })
  data.table(do.call(rbind, chain_list))[, epidemic := i]
}

read_and_get_samples <- function(i,
                                 run_date_in = run_date,
                                 number_str_in = number_str){
  
  get_samples_parallel <- function(k){
    samp <- data.table(dat$chain[[k]])
    llcomps <- dat$LLcomponents[[k]][, c('LL1','LL2','LL3')]
    samp <- cbind(samp, llcomps)
    samp[, job := chain_job]
    samp[, chain := k + length(dat$chain)*(chain_job - 1)]
    samp[, iteration := 1:nrow(samp)]
    samp
  }
  
  extract_data <- function(k){
    
    samp <- data.table(dat[[k]])
    
    # if in 2025/26, add blank parameters
    if(i == 3){
      NC <- ncol(samp)
      NIMD <- ifelse(output_details_file$saving_vector[6], 4, 0) # how many IMD spline pars?
      NCARE_INDIV <- ifelse(output_details_file$risk_ratios_fixed, 3, 6) # how many care pars?
      NPRIM <- ifelse(output_details_file$saving_vector[4], NCARE_INDIV, 0) # how many primary care pars?
      NSEC <- ifelse(output_details_file$saving_vector[5], NCARE_INDIV, 0) # how many secondary care pars?
      N_LL <- 6 # how many log-likelihood columns?
      NP <- NC - N_LL - NIMD # how many subtype-specific pars to add as blanks?
      if(!SUBTYPE_SPEC_RATES){NP <- NP - NPRIM - NSEC}
      samp <- cbind(samp[, 1:NP], 
                    matrix(0, ncol = NP, nrow = nrow(samp)),
                    samp[, (NP + 1):NC])
      colnames(samp) <- c(paste0('par ', 1:(NP + NC - N_LL)), colnames(samp)[((NP + NC - N_LL) + 1):ncol(samp)])
    }
    
    samp[, job := chain_job]
    samp[, chain := k + length(dat)*(chain_job - 1)]
    samp[, iteration := 1:nrow(samp)]
    samp
    
  }
  
  # files in directory
  date_files <- list.files(path = gsub('mcmc_samples.rds',number_str_in,.args[9]))
  
  # files with correct burn-in, thinning etc.
  date_files <- date_files[grepl(number_str_in, date_files)]
  
  # filter to those containing saving_vector (1/0 for fitted parameters)
  date_files <- date_files[grepl(saving_vector_str, date_files)]
  
  # files with correct index
  date_files <- date_files[grepl(paste0('INDEX',i), date_files)]
  
  # how many chain jobs for a given index
  chain_jobs <- suppressWarnings(unique(c(as.numeric(substr(date_files, 26, 26)),
                                          as.numeric(substr(date_files, 26, 27)))))
  if(sum(grepl('CHAIN1_', date_files)) == 0){chain_jobs <- chain_jobs[chain_jobs != 1]}
  chain_jobs <- chain_jobs[!is.na(chain_jobs)]
  total_chains <- length(chain_jobs)
  
  samples_out <- data.table()
  
  for(chain_job in chain_jobs){
    
    date_file <- date_files[grepl(paste0("CHAIN", chain_job, "_"), date_files)]
    if(length(date_file) > 1){ # only use most recently saved file
      
      date_multiple <- gsub('mcmc_samples_','',
           gsub(paste0("CHAIN", chain_job, "_"),"",
                gsub(paste0("INDEX", i, "_"),"",
                     gsub(paste0("_", saving_vector_str, ".rds"),"",
                          gsub(paste0(number_str_in, "_"),"",date_file)))))
      
      date_multiple <- as.Date(date_multiple, format = '%Y-%m-%d')
      date_keep <- max(date_multiple)
      
      date_file <- date_file[which(grepl(date_keep, date_file))]
      
    }
    # if still multiple files:
    if(length(date_file) != 1){stop(paste0('Too many eligible data files (', chain_job, ': ', date_file[1], ')'))}
    
    dat <- tryCatch(expr = suppressWarnings(readRDS(gsub('mcmc_samples.rds',paste0(number_str_in,'/',date_file),.args[9]))),
                    error = NA)
    
    if(length(dat) == 1){
      if(is.na(dat)){
        dat <- tryCatch(expr = suppressWarnings(readRDS(gsub('mcmc_samples.rds',paste0(number_str_in,'/',date_file),.args[9]))))
      }
    }
    
    list_samples <- if(save_all_flag){
      mclapply(1:length(dat), get_samples_parallel)
    }else{
        mclapply(1:length(dat), extract_data)
      }
    
    samples_out_CJ <- rbindlist(list_samples)
    
    samples_out <- rbind(samples_out, 
                         samples_out_CJ)
    
  }
  
  samples_out[, epidemic := i]
  
  return(samples_out)
}

# load most recently run settings (burn in, thinning, samples)

output_details_file <- if(manual_filename){
  readRDS(gsub('.rds', paste0('_', in_string,'.rds'), .args[9]))
}else{readRDS(.args[9])} 

number_str <- output_details_file$x[1]
run_date <- output_details_file$date
save_all_flag <- output_details_file$save_all
merge_flag <- output_details_file$using_previous_pars
if(merge_flag){
  merging_run <- output_details_file$previous_pars
}

# TODO Set this back to automatic for any future runs
SUBTYPE_SPEC_RATES <- F #output_details_file$subtype_specific_care_rates

saving_vector_str <- paste(output_details_file$saving_vector,collapse='')

message('\n------------\nDate run: ',as.character(run_date),'\n------------',sep='')
message('\n------------\nSettings: ',number_str,'\n------------\n',sep='')
message('\n------------\nSaved: ',ifelse(save_all_flag,'all','minimal'),'\n------------\n',sep='')
message('\n------------\nFitted parameters: ',saving_vector_str,'\n------------\n',sep='')
if(merge_flag){message('\n------------\nMerge with previous run (', merging_run,')\n------------\n',sep='')}

figure_filename <- function(string){
  paste0('figures/dummy_mcmc/parameters/',saving_vector_str,'/',string,'_',saving_vector_str,'.png')
}

# was it run on the HPC? The files saved differently
WAS_HPC <- output_details_file$HPC

if(WAS_HPC){
  
  m1 <- read_and_get_samples(1)
  m2 <- read_and_get_samples(2)
  m3 <- read_and_get_samples(3)
  
  if(merge_flag){ # merge with previous iterations, bump up iteration count
    
    m1_prev <- read_and_get_samples(1,
                                    output_details_file$previous_pars_date,
                                    merging_run)
    m2_prev <- read_and_get_samples(2,
                                    output_details_file$previous_pars_date,
                                    merging_run)
    m3_prev <- read_and_get_samples(3,
                                    output_details_file$previous_pars_date,
                                    merging_run)
    
    m1 <- rbind(m1_prev, m1[, iteration := iteration + max(m1_prev$iteration)])
    m2 <- rbind(m2_prev, m2[, iteration := iteration + max(m2_prev$iteration)])
    m3 <- rbind(m3_prev, m3[, iteration := iteration + max(m3_prev$iteration)])
    
  }
  
  # bind any non-empty data
  mcmc_samples <- data.table()
  for(t in 1:3){
    dt <- get(paste0('m',t))
    if(ncol(dt) > 1){
      mcmc_samples <- rbind(mcmc_samples, dt)
    }
  }
  
  # mcmc_samples[, c('LP','LPr') := NULL]
  
}else{
  
  number_date_str <- paste0(number_str, '_', run_date)
  
  mcmc_samples_list <- readRDS(gsub('.rds',paste0('_', number_date_str,'.rds'),.args[9]))
  mcmc_samples <- rbindlist(lapply(1:3, get_samples))
  mcmc_samples[, c('Lposterior','Lprior') := NULL]
  
}

total_fitted_pars <- unique(epid_pars$par_name)
total_fitted_pars <- total_fitted_pars[substr(total_fitted_pars, 1, 4) != 'Reff']
n_subtype_seasons <- nrow(epid_pars %>% select(subtype, season) %>% unique())
n_seasons <- n_distinct(epid_pars$season)
message('\n', length(total_fitted_pars),' fitted parameters, ', 
        n_subtype_seasons,' unique epidemics, over ', n_seasons,
        ' seasons.\n', sep = '')

epids_actual <- n_distinct(mcmc_samples$epidemic)
if(3 %in% unique(mcmc_samples$epidemic)){epids_actual <- epids_actual - 17/38}
total_actual_fitted_pars <- (ncol(mcmc_samples) - 8)*epids_actual
# message('\n', total_actual_fitted_pars,' posteriors in the mcmc_samples file.\n', sep = '') # TODO Fix this when not all pars fitted

message('\n', n_distinct(mcmc_samples$epidemic),' seasons in the mcmc_samples file.\n', sep = '')
message('\n', mcmc_samples %>% group_by(epidemic) %>% 
                     summarise(chains = n_distinct(chain)) %>% select(chains),' chains per season.\n', sep = '')

