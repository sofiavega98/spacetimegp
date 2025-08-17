# Script to run GP Model with separable ICM-RBF prior

args<-commandArgs(TRUE)
for (i in 1:length(args)) { eval (parse (text = args[[i]] )) }


# Load libraries
library(dplyr)
library(rstan)
options(mc.cores = parallel::detectCores())
rstan_options(auto_write = FALSE)

project_path <- "/n/dominici_nsaph_l3/Lab/projects/tc-mortality-mtgp/"

# Load functions
source(paste0(project_path,"0_functions.R"))

# Load data
load(paste0(project_path,"data/",TS,".Rdata"))

# Run separable RBF model
run_stan_model_ICM_pois(data, TS)
