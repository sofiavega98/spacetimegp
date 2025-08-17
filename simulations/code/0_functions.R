## Script for functions used in the simulation study
## Author: Sofia Vega


#' Simulate Spatiotemporal Data with Various Kernel Structures
#'
#' This function generates simulated spatiotemporal data using different kernel structures
#' (separable ICM-RBF, separable RBF-RBF, or nonseparable Gneiting) and distributions (Poisson or Normal).
#' The data is generated on a grid of spatial locations over multiple time points.
#'
#' @param kernel Character. Type of kernel to use:
#'   - "nonsep": Gneiting's non-separable spatiotemporal kernel
#'   - "sep": Separable spatiotemporal kernel
#'   - "ICM": Intrinsic Coregionalization Model
#' @param seed Integer. Random seed for reproducibility
#' @param n_counties Integer. Number of spatial locations (default: 49)
#' @param n_timepoints Integer. Number of time points (default: 15)
#' @param distribution Character. Type of distribution:
#'   - "poisson": Poisson distribution with log link
#'   - "normal": Normal distribution with identity link
#' @param spatial_lengthscale Numeric. Lengthscale parameter for spatial correlation (default: 0.3)
#' @param temporal_lengthscale Numeric. Lengthscale parameter for temporal correlation (default: 0.9)
#' @param J Integer. Number of latent factors for ICM kernel (default: 5)
#' 
#' @return A data frame containing:
#'   - kernel: Type of kernel used
#'   - county_id: Spatial location identifier
#'   - time: Time point identifier
#'   - lon: Longitude coordinate
#'   - lat: Latitude coordinate
#'   - gp_sample: Generated Gaussian process sample
#'   - mean: Mean of the distribution
#'   - count: Simulated response variable
#'
#' @examples
#' # Simulate Poisson data with separable kernel
#' data <- simulate_grid_data(kernel = "sep", seed = 1, distribution = "poisson")
#' 
#' # Simulate Normal data with nonseparable kernel
#' data <- simulate_grid_data(kernel = "nonsep", seed = 1, distribution = "normal")
simulate_grid_data <- function(kernel, seed, n_counties = 49, n_timepoints = 15, distribution = "poisson",
                               spatial_lengthscale = .3, temporal_lengthscale = .9, J = 5) {
  # Load required libraries
  library(MASS)
  
  # Step 1: Create spatial grid
  # Generate a 7x7 grid of locations and subset to desired number of counties
  county_grid <- expand.grid(lon = seq(0, 1, length.out = 7), lat = seq(0, 1, length.out = 7))
  county_grid <- county_grid[1:n_counties, ]
  
  # Step 2: Calculate distance matrices
  # Spatial distance matrix between all pairs of locations
  dist_matrix <- as.matrix(dist(county_grid))
  
  # Create normalized timepoints and their distance matrix
  timepoints <- seq(0, 1, length.out = n_timepoints)
  temporal_dist_matrix <- as.matrix(dist(timepoints))
  
  # Step 3: Initialize and compute covariance matrix based on kernel type
  if (kernel == "sep") {
    # Separable kernel parameters
    spatial_lengthscale <- spatial_lengthscale
    temporal_lengthscale <- temporal_lengthscale
    sigma <- 1
    
    # Initialize covariance matrix
    K <- matrix(0, nrow = n_counties * n_timepoints, ncol = n_counties * n_timepoints)
    
    # Compute covariance for each pair of space-time points
    for (i in seq_len(nrow(K))) {
      for (j in seq_len(ncol(K))) {
        # Extract spatial and temporal indices
        county_i <- (i - 1) %/% n_timepoints + 1
        time_i <- (i - 1) %% n_timepoints + 1
        county_j <- (j - 1) %/% n_timepoints + 1
        time_j <- (j - 1) %% n_timepoints + 1
        
        # Separable kernel formula:
        # K(s,t) = σ² * exp(-0.5(h/ℓₛ)²) * exp(-0.5(u/ℓₜ)²)
        K[i, j] <- sigma^2 * exp(-0.5 * (dist_matrix[county_i, county_j] / spatial_lengthscale)^2) * 
          exp(-0.5 * (temporal_dist_matrix[time_i, time_j] / temporal_lengthscale)^2)
      }
    }
    
    # Generate GP sample and response variable (same as nonsep)
    set.seed(1)
    gp_sample <- mvrnorm(1, mu = rep(0, nrow(K)), Sigma = K)
    
    if (distribution == "poisson") {
      mean <- exp(4 + gp_sample)
      set.seed(seed)
      count <- rpois(length(mean), lambda = mean)
    } else if (distribution == "normal") {
      mean <- 4 + gp_sample
      set.seed(seed)
      count <- rnorm(length(gp_sample), mean = mean, sd = 1)
    } else {
      stop("Invalid distribution. Choose from 'poisson' or 'normal'.")
    }
    
    return(data.frame(
      kernel = kernel,
      county_id = rep(seq_len(n_counties), each = n_timepoints),
      time = rep(seq_len(n_timepoints), times = n_counties),
      lon = rep(county_grid$lon, each = n_timepoints),
      lat = rep(county_grid$lat, each = n_timepoints),
      gp_sample = gp_sample,
      mean = mean,
      count = count
    ))
    
  } else if (kernel == "ICM") {
    # ICM kernel parameters
    J <- J                    # Number of latent factors
    sigma <- .4              # Overall variance
    temporal_lengthscale <- temporal_lengthscale
    
    # Generate random coefficients for latent processes
    set.seed(1)
    beta_matrix <- matrix(rnorm(n_counties * J), nrow = n_counties, ncol = J)
    
    # Compute spatial covariance matrix using latent factors
    K_unit <- beta_matrix %*% t(beta_matrix)
    
    # Initialize full covariance matrix
    K <- matrix(0, nrow = n_counties * n_timepoints, ncol = n_counties * n_timepoints)
    
    # Compute covariance for each pair of space-time points
    for (i in seq_len(nrow(K))) {
      for (j in seq_len(ncol(K))) {
        county_i <- (i - 1) %/% n_timepoints + 1
        time_i <- (i - 1) %% n_timepoints + 1
        county_j <- (j - 1) %/% n_timepoints + 1
        time_j <- (j - 1) %% n_timepoints + 1
        
        # ICM kernel formula:
        # K(s,t) = σ² * K_unit(s,s') * exp(-0.5(u/ℓₜ)²)
        K[i, j] <- sigma^2 * K_unit[county_i, county_j] * 
          exp(-0.5 * (temporal_dist_matrix[time_i, time_j] / temporal_lengthscale)^2)
      }
    }
    
    # Generate GP sample and response variable (same as other kernels)
    set.seed(1)
    gp_sample <- mvrnorm(1, mu = rep(0, nrow(K)), Sigma = K)
    
    if (distribution == "poisson") {
      mean <- exp(4 + gp_sample)
      set.seed(seed)
      count <- rpois(length(mean), lambda = mean)
    } else if (distribution == "normal") {
      mean <- 4 + gp_sample
      set.seed(seed)
      count <- rnorm(length(gp_sample), mean = mean, sd = 1)
    } else {
      stop("Invalid distribution. Choose from 'poisson' or 'normal'.")
    }
    
    return(data.frame(
      kernel = kernel,
      county_id = rep(seq_len(n_counties), each = n_timepoints),
      time = rep(seq_len(n_timepoints), times = n_counties),
      lon = rep(county_grid$lon, each = n_timepoints),
      lat = rep(county_grid$lat, each = n_timepoints),
      gp_sample = gp_sample,
      mean = mean,
      count = count
    ))
    
  } else if (kernel == "gneiting") {
    # Gneiting kernel parameters
    sigma <- 1
    a <- temporal_lengthscale
    c <- spatial_lengthscale
    alpha <- 1
    beta <- 1
    gamma <- 1
    d <- 2
    
    # Initialize covariance matrix
    K <- matrix(0, nrow = n_counties * n_timepoints, ncol = n_counties * n_timepoints)
    
    # Compute covariance for each pair of space-time points
    for (i in seq_len(nrow(K))) {
      for (j in seq_len(ncol(K))) {
        county_i <- (i - 1) %/% n_timepoints + 1
        time_i <- (i - 1) %% n_timepoints + 1
        county_j <- (j - 1) %/% n_timepoints + 1
        time_j <- (j - 1) %% n_timepoints + 1
        
        # Calculate distances
        h <- dist_matrix[county_i, county_j]
        u <- abs(timepoints[time_i] - timepoints[time_j])
        
        # Gneiting kernel formula:
        # K(s,t) = σ² * (1/ψ(u)^(βd/2)) * exp(-c*h^(2γ)/ψ(u)^(βγ))
        # where ψ(u) = (a|u|^(2α) + 1)
        psi_u <- (a * u^(2 * alpha) + 1)
        space_term <- exp(-c * h^(2 * gamma) / psi_u^(beta * gamma))
        time_term <- 1 / psi_u^(beta * d / 2)
        
        K[i, j] <- sigma^2 * time_term * space_term
      }
    }
    
    # Generate GP sample and response variable (same as other kernels)
    set.seed(1)
    gp_sample <- mvrnorm(1, mu = rep(0, nrow(K)), Sigma = K)
    
    if (distribution == "poisson") {
      mean <- exp(4 + gp_sample)
      set.seed(seed)
      count <- rpois(length(mean), lambda = mean)
    } else if (distribution == "normal") {
      set.seed(seed)
      mean <- 4 + gp_sample
      count <- rnorm(length(gp_sample), mean = mean, sd = 1)
    } else {
      stop("Invalid distribution. Choose from 'poisson' or 'normal'.")
    }
    
    return(data.frame(
      kernel = kernel,
      county_id = rep(seq_len(n_counties), each = n_timepoints),
      time = rep(seq_len(n_timepoints), times = n_counties),
      lon = rep(county_grid$lon, each = n_timepoints),
      lat = rep(county_grid$lat, each = n_timepoints),
      gp_sample = gp_sample,
      mean = mean,
      count = count
    ))
    
  } else {
    stop("Invalid kernel type. Choose from 'gneiting', 'sep', or 'ICM'.")
  } 
}

#' Format Data for Non-separable Gaussian Process Stan Model
#'
#' This function prepares data for fitting a non-separable Gaussian Process model using Stan.
#' It handles the creation of distance matrices and indices for spatial and temporal components.
#'
#' @param simulated_data Data frame containing the simulated data with columns:
#'   - county_id: Spatial location identifier
#'   - time: Time point identifier
#'   - lon: Longitude coordinate
#'   - lat: Latitude coordinate
#'   - count: Response variable
#' @param trt_counties Vector of county IDs that received treatment
#'
#' @return A list containing:
#'   - N: Number of time points
#'   - D: Number of spatial locations
#'   - n_k_f: Number of knots for basis functions
#'   - time_points: Vector of time points
#'   - y: Response variable vector
#'   - num_treated: Number of treated observations
#'   - control_idx: Indices of control observations
#'   - H: Vector of spatial distances
#'   - U: Vector of temporal distances
#'   - H_ind: Matrix of spatial distance indices
#'   - U_ind: Matrix of temporal distance indices
#'
#' @examples
#' # Format data for non-separable GP model
#' stan_data <- format_for_stan_nonsep(sim_data, trt_counties = c(1, 2, 3))
format_for_stan_nonsep <- function(simulated_data, trt_counties) {
  # Define treated counties
  trt_counties <- trt_counties
  
  # Order simulated_data by county_id
  simulated_data <- simulated_data[order(simulated_data$county_id), ]
  
  # Identify indices for Connecticut counties (treated) and only include times after time = 7
  treated_indices <- which(simulated_data$county_id %in% trt_counties & simulated_data$time > 7)
  
  # Total number of observations
  N <- length(unique(simulated_data$time))
  D <- length(unique(simulated_data$county_id))
  
  # Covariate and target variable
  x_covariate <- unique(simulated_data$time)
  y_target_variable <- simulated_data$count
  
  # Determine control indices (non-Connecticut counties)
  # Identifies the control group indices by excluding the indices of the treated group
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  # Compute spatial distance matrix H and its index matrix H_ind
  coords <- unique(simulated_data[, c("county_id", "lon", "lat")])
  H_matrix <- as.matrix(dist(coords[, c("lon", "lat")]))
  H <- as.vector(H_matrix)
  
  # Convert H and U into long vectors
  H_vec = as.vector(H)
  DN <- D * N
  H_ind <- matrix(0, nrow = D * N, ncol = D * N)
  
  for (i in 1:(D*N)) {
    for (j in 1:(D*N)) {
      unit_i <- ((i - 1) %/% N) + 1  # outer index is COUNTY
      unit_j <- ((j - 1) %/% N) + 1
      H_ind[i, j] <- (unit_i - 1) * D + unit_j
    }
  }
  
  
  # Make matrix of the H indices 
  #H_seq <- seq_along(H_vec)
  #H_temp <- c()
  
  #for(i in seq_len(length(H_seq) / D)) {
  # H_temp <- rbind(H_temp, matrix(H_seq[i], N, N))
  #}
  
  # H_ind <- H_temp
  # for(i in seq_len(D - 1)) {
  #  H_ind <- cbind(H_ind, H_temp + i * D)
  #}
  
  # Compute temporal distance matrix U and its index matrix U_ind
  # Temporal coordinates (time points)
  temporal_coords <- unique(simulated_data$time)
  U_matrix <- as.matrix(dist(temporal_coords))
  
  U <- as.vector(U_matrix)
  
  U_ind <- matrix(0, nrow = D * N, ncol = D * N)
  
  for (i in 1:(D*N)) {
    for (j in 1:(D*N)) {
      time_i <- ((i - 1) %% N) + 1
      time_j <- ((j - 1) %% N) + 1
      U_ind[i, j] <- (time_i - 1) * N + time_j
    }
  }
  
  # make matrix of the U indices
  # this should be an m*nxm*n matrix
  #U_seq <- 1:length(U)
  #U_seq_mat <- matrix(U_seq,N,N)
  #U_temp <- U_seq_mat
  #for(i in 1:(D-1)){
  #  U_temp <- rbind(U_temp,U_seq_mat)
  #}
  
  #U_ind <- c()
  # for(i in 1:(D)){ 
  #  U_ind <- cbind(U_ind,U_temp)
  #}
  
  #print(summary(H_ind))  # Should be in 1:(D*D)
  #print(summary(U_ind))  # Should be in 1:(N*N)
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    time_points = x_covariate,
    y = y_target_variable,
    num_treated = length(treated_indices),
    control_idx = control_indices,
    H = H,
    U = U,
    H_ind = H_ind,
    U_ind = U_ind
  )
}

#' Format Data for Separable Gaussian Process Stan Model
#'
#' This function prepares data for fitting a separable Gaussian Process model using Stan.
#' It handles the creation of spatial distance matrices and indices for the separable kernel structure.
#'
#' @param simulated_data Data frame containing the simulated data with columns:
#'   - county_id: Spatial location identifier
#'   - time: Time point identifier
#'   - lon: Longitude coordinate
#'   - lat: Latitude coordinate
#'   - count: Response variable
#' @param trt_counties Vector of county IDs that received treatment
#'
#' @return A list containing:
#'   - N: Number of time points
#'   - D: Number of spatial locations
#'   - n_k_f: Number of knots for basis functions
#'   - time_points: Vector of time points
#'   - y: Response variable vector
#'   - num_treated: Number of treated observations
#'   - control_idx: Indices of control observations
#'   - H: Vector of spatial distances
#'   - H_ind: Matrix of spatial distance indices
#'   - distance_matrix: Full spatial distance matrix
#'
#' @examples
#' # Format data for separable GP model
#' stan_data <- format_for_stan_sep(sim_data, trt_counties = c(1, 2, 3))
format_for_stan_sep <- function(simulated_data, trt_counties) {
  # Define treated counties
  trt_counties <- trt_counties
  
  # Order simulated_data by county_id
  simulated_data <- simulated_data[order(simulated_data$county_id), ]
  
  # Identify indices for Connecticut counties (treated) and only include times after time = 7
  treated_indices <- which(simulated_data$county_id %in% trt_counties & simulated_data$time > 7)
  
  # Total number of observations
  N <- length(unique(simulated_data$time))
  D <- length(unique(simulated_data$county_id))
  
  # Covariate and target variable
  x_covariate <- unique(simulated_data$time)
  y_target_variable <- simulated_data$count
  
  # Determine control indices (non-Connecticut counties)
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  # Compute spatial distance matrix H and its index matrix H_ind
  coords <- unique(simulated_data[, c("county_id", "lon", "lat")])
  H_matrix <- as.matrix(dist(coords[, c("lon", "lat")]))
  H <- as.vector(H_matrix)
  
  # Convert H and U into long vectors
  H_vec = as.vector(H)
  DN <- D * N
  H_ind <- matrix(0, nrow = D * N, ncol = D * N)
  
  for (i in 1:(D*N)) {
    for (j in 1:(D*N)) {
      unit_i <- ((i - 1) %/% N) + 1  # outer index is COUNTY
      unit_j <- ((j - 1) %/% N) + 1
      H_ind[i, j] <- (unit_i - 1) * D + unit_j
    }
  }
  
  
  # Make matrix of the H indices 
  #H_seq <- seq_along(H_vec)
  #H_temp <- c()
  
  #for(i in seq_len(length(H_seq) / D)) {
  # H_temp <- rbind(H_temp, matrix(H_seq[i], N, N))
  #}
  
  # H_ind <- H_temp
  # for(i in seq_len(D - 1)) {
  #  H_ind <- cbind(H_ind, H_temp + i * D)
  #}
  
  # Compute temporal distance matrix U and its index matrix U_ind
  # Temporal coordinates (time points)
  
  
  # make matrix of the U indices
  # this should be an m*nxm*n matrix
  #U_seq <- 1:length(U)
  #U_seq_mat <- matrix(U_seq,N,N)
  #U_temp <- U_seq_mat
  #for(i in 1:(D-1)){
  #  U_temp <- rbind(U_temp,U_seq_mat)
  #}
  
  #U_ind <- c()
  # for(i in 1:(D)){ 
  #  U_ind <- cbind(U_ind,U_temp)
  #}
  
  #print(summary(H_ind))  # Should be in 1:(D*D)
  #print(summary(U_ind))  # Should be in 1:(N*N)
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    time_points = x_covariate,
    y = y_target_variable,
    num_treated = length(treated_indices),
    control_idx = control_indices,
    H = H,
    H_ind = H_ind,
    distance_matrix = H_matrix 
  )
}

# Function to format data for poisson_RBF.stan
format_for_stan_sep <- function(simulated_data, trt_counties) {
  # Define treated counties
  trt_counties <- trt_counties
  
  # Order simulated_data by county_id
  simulated_data <- simulated_data[order(simulated_data$county_id), ]
  
  # Identify indices for Connecticut counties (treated) and only include times after time = 7
  treated_indices <- which(simulated_data$county_id %in% trt_counties & simulated_data$time > 7)
  
  # Total number of observations
  N <- length(unique(simulated_data$time))
  D <- length(unique(simulated_data$county_id))
  
  # Covariate and target variable
  x_covariate <- unique(simulated_data$time)
  y_target_variable <- simulated_data$count
  
  # Determine control indices (non-Connecticut counties)
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  # Compute spatial distance matrix H and its index matrix H_ind
  coords <- unique(simulated_data[, c("county_id", "lon", "lat")])
  H_matrix <- as.matrix(dist(coords[, c("lon", "lat")]))
  H <- as.vector(H_matrix)
  
  # Convert H and U into long vectors
  H_vec = as.vector(H)
  DN <- D * N
  H_ind <- matrix(0, nrow = D * N, ncol = D * N)
  
  for (i in 1:(D*N)) {
    for (j in 1:(D*N)) {
      unit_i <- ((i - 1) %/% N) + 1  # outer index is COUNTY
      unit_j <- ((j - 1) %/% N) + 1
      H_ind[i, j] <- (unit_i - 1) * D + unit_j
    }
  }
  
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    time_points = x_covariate,
    y = y_target_variable,
    num_treated = length(treated_indices),
    control_idx = control_indices,
    H = H,
    H_ind = H_ind,
    distance_matrix = H_matrix 
  )
}



# Function to format data for poisson.stan
#' Format Data for Intrinsic Coregionalization Model (ICM) Stan Model
#'
#' This function prepares data for fitting an Intrinsic Coregionalization Model using Stan.
#' The ICM model uses latent factors to capture spatial dependencies.
#'
#' @param simulated_data Data frame containing the simulated data with columns:
#'   - county_id: Spatial location identifier
#'   - time: Time point identifier
#'   - count: Response variable
#' @param trt_counties Vector of county IDs that received treatment
#'
#' @return A list containing:
#'   - N: Number of time points
#'   - D: Number of spatial locations
#'   - n_k_f: Number of knots for basis functions
#'   - x: Vector of time points
#'   - y: Response variable vector
#'   - num_treated: Number of treated observations
#'   - control_idx: Indices of control observations
#'
#' @examples
#' # Format data for ICM model
#' stan_data <- format_for_stan_ICM(sim_data, trt_counties = c(1, 2, 3))
format_for_stan_ICM <- function(simulated_data, trt_counties) {
  # Define treated counties
  trt_counties <- trt_counties
  
  # Order simulated_data by county_id
  simulated_data <- simulated_data[order(simulated_data$county_id), ]
  
  # Identify indices for Connecticut counties (treated) and only include times after time = 7
  treated_indices <- which(simulated_data$county_id %in% trt_counties & simulated_data$time > 7)
  
  # Total number of observations
  N <- length(unique(simulated_data$time))
  D <- length(unique(simulated_data$county_id))
  
  # Covariate and target variable
  x_covariate <- unique(simulated_data$time)
  y_target_variable <- simulated_data$count
  
  # Determine control indices (non-Connecticut counties)
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    x = x_covariate,
    y = y_target_variable,
    num_treated = length(treated_indices),
    control_idx = control_indices
  )
}

#' Format Data for Normal Intrinsic Coregionalization Model (ICM) Stan Model
#'
#' This function prepares data for fitting a Normal Intrinsic Coregionalization Model using Stan.
#' The ICM model uses latent factors to capture spatial dependencies, with a Normal likelihood.
#'
#' @param simulated_data Data frame containing the simulated data with columns:
#'   - county_id: Spatial location identifier
#'   - time: Time point identifier
#'   - count: Response variable
#' @param trt_counties Vector of county IDs that received treatment
#'
#' @return A list containing:
#'   - N: Number of time points
#'   - D: Number of spatial locations
#'   - n_k_f: Number of knots for basis functions
#'   - x: Vector of time points
#'   - y: Matrix of response variables (time points × locations)
#'   - num_treated: Number of treated observations
#'   - control_idx: Indices of control observations
#'
#' @examples
#' # Format data for Normal ICM model
#' stan_data <- format_for_stan_ICM_normal(sim_data, trt_counties = c(1, 2, 3))
format_for_stan_ICM_normal <- function(simulated_data, trt_counties) {
  # Define treated counties
  trt_counties <- trt_counties
  
  # Order simulated_data by county_id
  simulated_data <- simulated_data[order(simulated_data$county_id), ]
  
  # Identify indices for Connecticut counties (treated) and only include times after time = 7
  treated_indices <- which(simulated_data$county_id %in% trt_counties & simulated_data$time > 7)
  
  # Total number of observations
  N <- length(unique(simulated_data$time))
  D <- length(unique(simulated_data$county_id))
  
  # Covariate and target variable
  x_covariate <- unique(simulated_data$time)
  y_target_variable <- simulated_data$count
  
  # Determine control indices (non-Connecticut counties)
  control_indices <- setdiff(seq_along(y_target_variable), treated_indices)
  
  list(
    N = N,
    D = D,
    n_k_f = 15,
    x = x_covariate,
    y = matrix(y_target_variable, nrow=N, ncol = D, byrow = T),
    num_treated = length(treated_indices),
    control_idx = control_indices
  )
}

#' Run Simulation and Fit ICM Poisson Model
#'
#' This function runs a simulation and fits an Intrinsic Coregionalization Model (ICM)
#' with Poisson likelihood using Stan. It handles data formatting, model compilation,
#' and saving of results.
#'
#' @param seed_value Integer. Random seed for reproducibility
#' @param simulated_data Data frame containing the simulated data
#' @param kernel_choice Character. Type of kernel used for simulation
#' @param trt_counties Vector of county IDs that received treatment
#'
#' @return The fitted Stan model object
#'
#' @examples
#' # Run simulation and fit ICM Poisson model
#' fit <- run_simulation_and_stan_model_ICM_pois(
#'   seed_value = 1,
#'   simulated_data = sim_data,
#'   kernel_choice = "ICM",
#'   trt_counties = c(1, 2, 3)
#' )
run_simulation_and_stan_model_ICM_pois <- function(seed_value, simulated_data, kernel_choice, trt_counties) {
  
  # Simulate data using chosen kernel and seed
  #simulated_data <- simulate_dataset(kernel_choice, seed_value)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_ICM(simulated_data, trt_counties)
  
  # Load Stan model
  stan_model <- stan_model(paste0(wd,"/code/simulations/STAN/poisson_ICM.stan"),auto_write=F)
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f','f_samples'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0("simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(wd, "/code/simulations/results/poisson/ICM/stan_fit_", kernel_choice, "_seed_", seed_value, ".rds"))
  
}

# Main function to run simulation and Stan ICM model
run_simulation_and_stan_model_ICM_normal <- function(seed_value, simulated_data, kernel_choice, trt_counties) {
  
  # Simulate data using chosen kernel and seed
  #simulated_data <- simulate_dataset(kernel_choice, seed_value)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_ICM_normal(simulated_data, trt_counties)
  
  # Load Stan model
  stan_model <- stan_model(paste0(wd,"/code/simulations/STAN/normal_ICM.stan"),auto_write=F)
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f','f_samples'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0("simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(wd, "/code/simulations/results/normal/ICM/stan_fit_", kernel_choice, "_seed_", seed_value, ".rds"))
  
}



#' Run Simulation and Fit Separable Poisson Model
#'
#' This function runs a simulation and fits a separable Gaussian Process model
#' with Poisson likelihood using Stan. It handles data formatting, model compilation,
#' and saving of results.
#'
#' @param seed_value Integer. Random seed for reproducibility
#' @param simulated_data Data frame containing the simulated data
#' @param kernel_choice Character. Type of kernel used for simulation
#' @param trt_counties Vector of county IDs that received treatment
#'
#' @return The fitted Stan model object
#'
#' @examples
#' # Run simulation and fit separable Poisson model
#' fit <- run_simulation_and_stan_model_sep_pois(
#'   seed_value = 1,
#'   simulated_data = sim_data,
#'   kernel_choice = "sep",
#'   trt_counties = c(1, 2, 3)
#' )
run_simulation_and_stan_model_sep_pois <- function(seed_value, simulated_data, kernel_choice, trt_counties) {
  library(rstan)
  options(mc.cores = parallel::detectCores())
  rstan_options(auto_write = FALSE)
  # Simulate data using chosen kernel and seed
  #simulated_data <- simulate_dataset(kernel_choice, seed_value)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_sep(simulated_data, trt_counties)
  
  # Load Stan model
  stan_model <- stan_model(paste0(wd,"/code/simulations/STAN/poisson_RBF.stan"),auto_write=F)
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f_samples'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0(wd, "simulations_smaller/data/"simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(wd, "/code/simulations/results/poisson/sep/stan_fit_", kernel_choice, "_seed_", seed_value, ".rds"))
  
}

# Main function to run simulation and Stan normal separable model
run_simulation_and_stan_model_sep_normal <- function(seed_value, simulated_data, kernel_choice, trt_counties) {
  library(rstan)
  options(mc.cores = parallel::detectCores())
  rstan_options(auto_write = FALSE)
  # Simulate data using chosen kernel and seed
  #simulated_data <- simulate_dataset(kernel_choice, seed_value)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_sep(simulated_data, trt_counties)
  
  # Load Stan model
  stan_model <- stan_model(paste0(wd,"/code/STAN/normal_RBF.stan"),auto_write=F)
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f_samples'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0(wd, "simulations_smaller/data/"simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(wd, "/code/simulations/results/normal/sep/stan_fit_", kernel_choice, "_seed_", seed_value, ".rds"))
  
}


# Main function to run simulation and Stan nonseparable model
#' Run Simulation and Fit Non-separable Poisson Model
#'
#' This function runs a simulation and fits a non-separable Gaussian Process model
#' with Poisson likelihood using Stan. It handles data formatting, model compilation,
#' and saving of results.
#'
#' @param seed_value Integer. Random seed for reproducibility
#' @param simulated_data Data frame containing the simulated data
#' @param kernel_choice Character. Type of kernel used for simulation
#' @param trt_counties Vector of county IDs that received treatment
#'
#' @return The fitted Stan model object
#'
#' @examples
#' # Run simulation and fit non-separable Poisson model
#' fit <- run_simulation_and_stan_model_nonsep_pois(
#'   seed_value = 1,
#'   simulated_data = sim_data,
#'   kernel_choice = "nonsep",
#'   trt_counties = c(1, 2, 3)
#' )
run_simulation_and_stan_model_nonsep_pois <- function(seed_value, simulated_data, kernel_choice, trt_counties) {
  library(rstan)
  options(mc.cores = parallel::detectCores())
  rstan_options(auto_write = FALSE)
  # Simulate data using chosen kernel and seed
  #simulated_data <- simulate_dataset(kernel_choice, seed_value)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_nonsep(simulated_data, trt_counties)
  
  # Load Stan model
  stan_model <- stan_model(paste0(wd,"/code/STAN/poisson_nonsep.stan"),auto_write=F)
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f_samples'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0(wd, "simulations_small/data/"simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(wd, "code/simulations/results/poisson/nonsep/stan_fit_", kernel_choice, "_seed_", seed_value, ".rds"))
  
}


# Main function to run simulation and Stan normal nonseparable model
run_simulation_and_stan_model_nonsep_normal <- function(seed_value, simulated_data, kernel_choice, trt_counties) {
  library(rstan)
  options(mc.cores = parallel::detectCores())
  rstan_options(auto_write = FALSE)
  # Simulate data using chosen kernel and seed
  #simulated_data <- simulate_dataset(kernel_choice, seed_value)
  
  # Format data for Stan model
  stan_data_list <- format_for_stan_nonsep(simulated_data, trt_counties)
  
  # Load Stan model
  stan_model <- stan_model(paste0(wd,"/code/STAN/normal_nonsep.stan"),auto_write=F)
  
  # Run Stan model 
  print("Begin Sampling")
  stan_fit <- sampling(stan_model, data=stan_data_list, chains = 1, iter = 1000, 
                       warmup=500, pars = c('f_samples', 'f_draw', 'export_sigma_global',
                                            'export_beta', 'export_alpha', 'export_gamma',
                                            'export_lengthscale_time', 'export_lengthscale_space'), init_r = .1, seed = 300, save_warmup = FALSE)
  print("Finished Sampling")
  
  # Save results to files
  #saveRDS(simulated_data, file=paste0(wd, "simulations_small/data/"simulated_data_", kernel_choice, "_seed_", seed_value, ".rds"))
  saveRDS(stan_fit, file=paste0(wd, "code/simulations/results/normal/nonsep/stan_fit_", kernel_choice, "_seed_", seed_value, ".rds"))
  
}

