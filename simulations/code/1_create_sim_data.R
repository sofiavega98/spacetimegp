# Script to get simulated data


# Load packages
library(tidyverse)
library(netdiffuseR)
library(mvtnorm)

wd = "/n/holylfs05/LABS/nethery_lab/Users/svega/gp_nonsep/"

# Source functions for simulations
source(paste0(wd,"code/simulations/code/0_functions.R"))

## Poisson ##

for(i in 1:100){
  
  kernel_choice <- "ICM"
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, distribution = "poisson")
  
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_pois_data_", kernel_choice, "_seed_", i, ".rds"))
  
  kernel_choice <- "sep"
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, distribution = "poisson")
  
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_pois_data_", kernel_choice, "_seed_", i, ".rds"))
  
  ## Used for functional boxplots ## 
  kernel_choice <- "gneiting"
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, spatial_lengthscale = 8, temporal_lengthscale = 1.75, distribution = "poisson")
  
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_pois_data_gneiting_v2_seed_", i, ".rds"))
  
  ## Used for simulation study ##
  kernel_choice <- "gneiting"
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, spatial_lengthscale = 8, temporal_lengthscale = 1.75, distribution = "poisson")
  
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_pois_data_gneiting_v3_seed_", i, ".rds"))
  

}

## Normal ##

for(i in 1:100){
  
  kernel_choice <- "ICM"
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, distribution = "normal")
  
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_normal_data_", kernel_choice, "_seed_", i, ".rds"))
  
  kernel_choice <- "sep"
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, distribution = "normal")
  
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_normal_data_", kernel_choice, "_seed_", i, ".rds"))
  
   
  ## Used for functional boxplots ## 
  kernel_choice <- "gneiting"
  
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, distribution = "normal")
  
  
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_normal_data_gneiting_v2_seed_", i, ".rds"))
  
  ## Used for simulation study ##
  kernel_choice <- "gneiting"
  
  # Simulate data using chosen kernel and seed
  simulated_data <- simulate_grid_data(kernel = kernel_choice, seed = i, n_counties = 49, 
                                       n_timepoints = 15, spatial_lengthscale = 8, temporal_lengthscale = 1.75, distribution = "normal")
  # Save results to files
  saveRDS(simulated_data, file=paste0(wd, "code/simulations/data/simulated_normal_data_gneiting_v3_seed_", i, ".rds"))
  
  
}



