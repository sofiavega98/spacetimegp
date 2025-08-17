# Practical considerations for Gaussian Process modeling for causal inference quasi-experimental studies with panel data

This repository contains R code and analysis for research work on Gaussian Process modeling for causal inference quasi-experimental studies with panel data. The project includes various components for simulation, case studies, and applications using R and Stan.

## Project Structure

### `application/`: Real Data Application
This directory contains code for applying the methods to real data (Katrina case study):
- `0_functions.R`: Core functions for the application analysis
- `1_prepare_data.R`: Data preparation and preprocessing for the application
- `2_run_model_ICM_FE.R`: Run Intrinsic Coregionalization Model with fixed effects
- `2_run_model_nonsep_FE.R`: Run non-separable model with fixed effects
- `2_run_model_sep_FE.R`: Run separable model with fixed effects
- `3_analyze_results.R`: Analysis and interpretation of model results
- `4_est_functional_boxplots.R`: Functional boxplot estimation for results
- `STAN/`: Stan models for the application
  - `poisson_ICM.stan`: ICM Poisson model with fixed effects
  - `poisson_nonsep_FE.stan`: Non-separable Poisson model with fixed effects
  - `poisson_RBF_FE.stan`: RBF Poisson model with fixed effects
- `figures/`: Generated figures from the application
- `tables/`: Generated tables and results
- `shell_scripts/`: Shell scripts for running models on computing clusters

### `kernel_demo/`: Kernel Function Demonstrations
This directory contains code for demonstrating and analyzing kernel functions and their properties:
- `0_functions.R`: Core functions for kernel operations and calculations
- `1_create_sim_data.R`: Data generation for kernel demonstrations
- `2_calculate_weights.R`: Weight calculations for kernel functions
- `3_analyze_unit6_weights.R`: Analysis of unit weights
- `fig1_view_kernel_3d.R`: 3D visualization of kernel functions
- `figS2_gneiting_param_comparison.R`: Gneiting parameter comparison analysis

### `simulations/`: Simulation Code
This directory contains code for running various simulations:
- `code/0_functions.R`: Core simulation functions
- `code/1_create_sim_data.R`: Data generation for simulations
- `code/2_run_simulations_normal.R`: Normal distribution simulations
- `code/2_run_simulations_poisson.R`: Poisson distribution simulations
- `code/3_export_results_normal.R`: Export normal simulation results
- `code/3_export_results_poisson.R`: Export Poisson simulation results
- `code/4_export_avg_runtime.R`: Export average runtime statistics
- `code/5_plot_counts_paper.R`: Visualization of simulation results for paper
- `code/6_demo_est_functional_boxplots.R`: Demonstration of functional boxplot estimation
- `code/STAN/`: Stan models for simulations
  - Normal models:
    - `normal_nonsep.stan`: Non-separable normal model
    - `normal_RBF.stan`: Radial Basis Function normal model
    - `normal_ICM.stan`: Intrinsic Coregionalization Model
  - Poisson models:
    - `poisson_nonsep.stan`: Non-separable Poisson model
    - `poisson_RBF.stan`: RBF Poisson model
    - `poisson_ICM.stan`: ICM Poisson model
- `figures/`: Generated figures from simulations
- `tables/`: Generated tables and simulation results
- `shell_scripts/`: Shell scripts for running simulations on computing clusters

## Setup Instructions

1. Clone this repository:
```bash
git clone [repository-url]
cd [repository-name]
```

2. Install R (version 4.0.0 or later) from [CRAN](https://cran.r-project.org/)

3. Install required R packages:
```R
install.packages(c("tidyverse", "rstan", "ggplot2", "dplyr", "tidyr", "purrr", "magrittr", "knitr", "rmarkdown"))
```

4. Install Stan:
```R
install.packages("rstan")
```

## Usage Instructions

### Real Data Application
1. Start with `application/0_functions.R` to understand the core functions
2. Prepare your data using `application/1_prepare_data.R`
3. Run models based on your needs:
   - ICM model: `application/2_run_model_ICM_FE.R`
   - Non-separable model: `application/2_run_model_nonsep_FE.R`
   - Separable model: `application/2_run_model_sep_FE.R`
4. Analyze results using `application/3_analyze_results.R`
5. Generate functional boxplots with `application/4_est_functional_boxplots.R`

### Kernel Demonstrations
1. Start with `kernel_demo/0_functions.R` to understand the core kernel functions
2. Run `kernel_demo/1_create_sim_data.R` to generate demonstration data
3. Use `kernel_demo/2_calculate_weights.R` to compute kernel weights
4. Analyze results with `kernel_demo/3_analyze_unit6_weights.R`
5. Visualize kernels in 3D using `kernel_demo/fig1_view_kernel_3d.R`
6. Compare Gneiting parameters with `kernel_demo/figS2_gneiting_param_comparison.R`

### Running Simulations
1. Begin with `simulations/code/0_functions.R` to set up simulation functions
2. Generate simulation data using `simulations/code/1_create_sim_data.R`
3. Run simulations:
   - For normal distributions: `simulations/code/2_run_simulations_normal.R`
   - For Poisson distributions: `simulations/code/2_run_simulations_poisson.R`
4. Export results:
   - Normal results: `simulations/code/3_export_results_normal.R`
   - Poisson results: `simulations/code/3_export_results_poisson.R`
   - Runtime statistics: `simulations/code/4_export_avg_runtime.R`
5. Visualize results using `simulations/code/5_plot_counts_paper.R`
6. Demonstrate functional boxplots with `simulations/code/6_demo_est_functional_boxplots.R`

### Using Stan Models
1. Choose the appropriate model from the STAN directories based on your needs:
   - Application models in `application/STAN/` for real data analysis
   - Simulation models in `simulations/code/STAN/` for simulation studies
   - Normal models for continuous data
   - Poisson models for count data
2. Compile the model in R:
```R
library(rstan)
model <- stan_model("path/to/your_model.stan")
```
3. Prepare your data according to the model's requirements
4. Run the model:
```R
fit <- sampling(model, data = your_data, chains = 4, iter = 2000)
```

## Dependencies

The project requires the following main dependencies:
- R 4.0.0+
- rstan
- tidyverse
- ggplot2
- dplyr
- tidyr
- purrr
- magrittr
- knitr
- rmarkdown

