## Script to create functions for TS application

project_path <- "/n/dominici_nsaph_l3/Lab/projects/tc-mortality-mtgp/"

# Function to format data for poisson_nonsep_FE.stan
format_for_stan_nonsep <- function(data) {
  # Order Data by fips
  data <- data[order(data$fips), ]
  
  # Identify treated indices
  treated <- data %>% filter(exposed == 1)
  treated_indices <- which((data$fips %in% treated$fips) & (data$time %in% treated$time))
  
  # Total number of observations
  N <- length(unique(data$time))
  D <- length(unique(data$fips))
  
  # Covariate and target variable
  x_covariate <- unique(data$time)
  y_target_variable <- data$deaths
  offs <- data$allmed_denom
  
  # Determine control indices 
  # Identifies the control group indices by excluding the indices of the treated group
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  # Compute spatial distance matrix H and its index matrix H_ind
  coords <- unique(data[, c("fips", "lon", "lat")])
  H_matrix <- distm(coords[, c("lon", "lat")], fun = distHaversine) / 1609.34  # meters → miles
  
  H <- as.vector(H_matrix)
  
  # Convert H and U into long vectors
  H_vec = as.vector(H)
  
  # Make matrix of the H indices 
  H_seq <- seq_along(H_vec)
  H_temp <- c()
  
  for(i in seq_len(length(H_seq) / D)) {
   H_temp <- rbind(H_temp, matrix(H_seq[i], N, N))
  }
  
   H_ind <- H_temp
   for(i in seq_len(D - 1)) {
    H_ind <- cbind(H_ind, H_temp + i * D)
  }
  
  # Compute temporal distance matrix U and its index matrix U_ind
  # Temporal coordinates (time points)
  temporal_coords <- unique(data$time)
  U_matrix <- as.matrix(dist(temporal_coords))
  
  U <- as.vector(U_matrix)
  
  
  # make matrix of the U indices
  # this should be an m*nxm*n matrix
  U_seq <- 1:length(U)
  U_seq_mat <- matrix(U_seq,N,N)
  U_temp <- U_seq_mat
  for(i in 1:(D-1)){
    U_temp <- rbind(U_temp,U_seq_mat)
  }
  
  U_ind <- c()
   for(i in 1:(D)){ 
    U_ind <- cbind(U_ind,U_temp)
  }
  
  #print(summary(H_ind))  # Should be in 1:(D*D)
  #print(summary(U_ind))  # Should be in 1:(N*N)
  unit_idx <- rep(1:D, each = N)  
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    time_points = x_covariate,
    y = y_target_variable,
    offs = offs,
    num_treated = length(treated_indices),
    control_idx = control_indices,
    H = H,
    U = U,
    H_ind = H_ind,
    U_ind = U_ind,
    unit_idx = unit_idx
  )
}


# Function to format data for poisson_RBF_FE.stan
format_for_stan_sep_FE <- function(data) {
  
  # Order Data by fips
  data <- data[order(data$fips), ]
  
  # Identify treated indices
  treated <- data %>% filter(exposed == 1)
  treated_indices <- which((data$fips %in% treated$fips) & (data$time %in% treated$time))
  
  # Total number of observations
  N <- length(unique(data$time))
  D <- length(unique(data$fips))
  
  # Covariate and target variable
  x_covariate <- unique(data$time)
  y_target_variable <- data$deaths
  offs <- data$allmed_denom
  
  # Determine control indices 
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  # Compute spatial distance matrix H and its index matrix H_ind
  coords <- unique(data[, c("fips", "lon", "lat")])
  H_matrix <- distm(coords[, c("lon", "lat")], fun = distHaversine) / 1609.34  # meters → miles
  H <- as.vector(H_matrix)
  
  # Convert H and U into long vectors
  H_vec = as.vector(H)
  
  # Make matrix of the H indices 
  H_seq <- seq_along(H_vec)
  H_temp <- c()
  
  for(i in seq_len(length(H_seq) / D)) {
    H_temp <- rbind(H_temp, matrix(H_seq[i], N, N))
  }
  
  H_ind <- H_temp
  for(i in seq_len(D - 1)) {
    H_ind <- cbind(H_ind, H_temp + i * D)
  }
  
  unit_idx <- rep(1:D, each = N)  
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    time_points = x_covariate,
    y = y_target_variable,
    offs = offs,
    num_treated = length(treated_indices),
    control_idx = control_indices,
    H = H,
    H_ind = H_ind,
    distance_matrix = H_matrix,
    unit_idx = unit_idx
  )
}



# Function to format data for poisson_ICM.stan
format_for_stan_ICM <- function(data) {
  
  # Order Data by fips
  data <- data[order(data$fips), ]
  
  # Identify treated indices 
  treated <- data %>% filter(exposed == 1)
  treated_indices <- which((data$fips %in% treated$fips) & (data$time %in% treated$time))
  
  # Total number of observations
  N <- length(unique(data$time))
  D <- length(unique(data$fips))
  
  # Covariate and target variable
  x_covariate <- unique(data$time)
  y_target_variable <- data$deaths
  offs <- matrix(data$allmed_denom, nrow= N, ncol = D)
  
  # Determine control indices
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    x = x_covariate,
    y = y_target_variable,
    population = offs,
    num_treated = length(treated_indices),
    control_idx = control_indices
  )
}



# Main script to run Stan separable ICM-RBF model (already includes FE)
run_stan_model_ICM_pois <- function(data, TS) {
  
  # Simulate data using chosen kernel and seed
  #simulated_data <- simulate_dataset(kernel_choice, seed_value)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_ICM(data)
  
  # Load Stan model
  stan_model <- stan_model(paste0(project_path,"STAN/poisson_ICM.stan"))
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f','f_samples'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0("simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit,  file=paste0(project_path,"results/",TS,"_ICM_FE.rds"))
  
}


# Main script to run Stan separable RBF-RBF model with FE
run_stan_model_sep_pois_FE <- function(data, TS) {
  library(rstan)
  options(mc.cores = parallel::detectCores())
  rstan_options(auto_write = FALSE)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_sep_FE(data)
  
  # Load Stan model
  stan_model <- stan_model(paste0(project_path,"/STAN/poisson_RBF_FE.stan",auto_write=F))
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f_samples'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0(wd, "simulations_smaller/data/"simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(project_path,"/results/",TS,"_sep_FE.rds"))
  
}


# Main script to run Stan nonseparable Gneiting model with FE
run_stan_model_nonsep_pois_FE <- function(data, TS) {
  library(rstan)
  options(mc.cores = parallel::detectCores())
  rstan_options(auto_write = FALSE)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_nonsep(data)
  
  # Load Stan model
  stan_model <- stan_model(paste0(project_path,"STAN/poisson_nonsep_FE.stan"))
  
  
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0(wd, "simulations_small/data/"simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(project_path,"results/",TS,"_nonsep_FE.rds"))
  
}














