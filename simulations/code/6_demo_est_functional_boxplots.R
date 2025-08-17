# Calculate functional boxplot for demo section
# Simulate data according to sep, ICM, and nonsep_v2
# nonsep_v2 aligns with demo plots
# Run all 3 using nonsep kernel model

# Creates Figure 7 in paper 

# ---------------------------------------------------------------------
# Load Required Libraries
# ---------------------------------------------------------------------
library(dplyr)
library(tidyr)
library(fda)       # for fbplot
library(geosphere)

# ---------------------------------------------------------------------
# Define Gneiting Covariance Function
# ---------------------------------------------------------------------
gneiting_cov <- function(h, u, sigma2, beta, alpha, gamma, a, c) {
  denom <- 1/a * abs(u)^(2 * alpha) + 1
  cov <- sigma2 / denom^(beta / 2) * exp(-1/c * abs(h)^(2 * gamma) / denom^(beta * gamma))
  return(cov)
}

# ---------------------------------------------------------------------
# Parametric f̂ₕ(u) Estimator Using Stan Parameters
# ---------------------------------------------------------------------
estimate_fhat_from_data_parametric <- function(data, n_timepoints, H,
                                               sigma2, beta, alpha, gamma, a, c,
                                               max_u = NULL) {
  if (is.null(max_u)) max_u <- n_timepoints - 1
  counties <- sort(unique(data$county_id))
  n_counties <- length(counties)
  fhat_list <- list()
  
  for (i in 1:(n_counties - 1)) {
    for (j in (i + 1):n_counties) {
      f_hat <- numeric(max_u + 1)
      h <- H[i, j]
      C_h0 <- gneiting_cov(h, 0, sigma2, beta, alpha, gamma, a, c)
      C_00 <- gneiting_cov(0, 0, sigma2, beta, alpha, gamma, a, c)
      
      if (abs(C_h0) < 1e-9 || abs(C_00) < 1e-9) {
        f_hat[] <- NA
      } else {
        for (u in 0:max_u) {
          C_hu <- gneiting_cov(h, u, sigma2, beta, alpha, gamma, a, c)
          C_0u <- gneiting_cov(0, u, sigma2, beta, alpha, gamma, a, c)
          f_hat[u + 1] <- (C_hu / C_h0) - (C_0u / C_00)
        }
      }
      
      fhat_list[[paste0("(", counties[i], ",", counties[j], ")")]] <- f_hat
    }
  }
  
  fhat_matrix <- do.call(cbind, fhat_list)
  fhat_matrix <- fhat_matrix[, colSums(is.na(fhat_matrix)) < nrow(fhat_matrix), drop = FALSE]
  if (ncol(fhat_matrix) == 0) return(NULL)
  return(fhat_matrix)
}

# ---------------------------------------------------------------------
# Side-by-Side f̂ₕ(u) Plots for Different Kernels
# ---------------------------------------------------------------------
# Settings
kernel_choices <- c("ICM", "sep", "gneiting_v2")
titles <- c("Separable ICM-RBF", "Separable RBF-RBF", "Nonseparable Gneiting")
wd <- "/n/holylfs05/LABS/nethery_lab/Users/svega/gp_nonsep/"
seed_value <- 1
n_counties <- 49
n_timepoints <- 15
max_u <- 14

# Spatial Grid & Distance
county_grid <- expand.grid(lon = seq(0, 1, length.out = 7),
                           lat = seq(0, 1, length.out = 7))
county_grid <- county_grid[1:n_counties, ]
H <- as.matrix(dist(county_grid))

###########################################
## Figure 7: Functional Boxplot for Demo ##
###########################################

png(paste0(wd,"code/simulations/figures/figure7_est_functional_boxplots.png"), width = 1200, height = 600, res = 200)


# Set up plot layout
par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
y_range <- NULL
fhat_all <- list()

# Loop through kernels
for (k in seq_along(kernel_choices)) {
  kernel <- kernel_choices[k]
  
  # Load Stan fit & Simulated Data
  stan_fit_file <- paste0(wd, "code/simulations/results/normal/nonsep_oldprior/stan_fit_", kernel, "_seed_", seed_value, ".rds")
  sim_data_file <- paste0(wd, "code/simulations/data/simulated_normal_data_", kernel, "_seed_", seed_value, ".rds")
  stan_fit <- readRDS(stan_fit_file)
  posterior <- rstan::extract(stan_fit)
  data <- readRDS(sim_data_file)
  data <- data %>% mutate(county_id = as.integer(factor(county_id)))
  
  # Extract posterior means
  sigma2 <- median(posterior$export_sigma_global^2)
  beta   <- median(posterior$export_beta)
  alpha  <- median(posterior$export_alpha)
  gamma  <- median(posterior$export_gamma)
  a      <- median(posterior$export_lengthscale_time)
  c      <- median(posterior$export_lengthscale_space)
  
  # Estimate f̂ₕ(u)
  fhat_matrix <- estimate_fhat_from_data_parametric(data,
                                                    n_timepoints,
                                                    H,
                                                    sigma2, beta, alpha, gamma, a, c,
                                                    max_u = max_u)
  fhat_all[[k]] <- fhat_matrix
  if (!is.null(fhat_matrix)) {
    y_range <- range(c(y_range, range(fhat_matrix, na.rm = TRUE)))
  }
}


# Final plotting loop
for (k in seq_along(kernel_choices)) {
  fhat_matrix <- fhat_all[[k]]
  if (!is.null(fhat_matrix)) {
    fbplot(fit = fhat_matrix,
           x = 0:max_u,
           xlab = "Temporal Lag (u)",
           ylab = expression(hat(f)[h](u)),
           main = titles[k],
           ylim = y_range)
    abline(h = 0, col = "red", lty = 2)
  } else {
    plot.new()
    title(main = paste(titles[k], "\n(no curves)"))
  }
}

dev.off()  # Close the PNG device

######################################################

## Additional summaries

# ----------------------------------------------------
# Look at the proportion of MCMC samples with eta=0 
# (or eta < some small number if we don't allow eta=0 exactly).
# ----------------------------------------------------

# Build a summary table of separability for each kernel

# Pre-allocate storage
prop_exact_zero <- numeric(length(kernel_choices))
prop_near_zero  <- numeric(length(kernel_choices))

# Re-run the β‐check for each saved posterior (in fhat_all you only stored f̂; we need posterior draws)
for (k in seq_along(kernel_choices)) {
  # reload posterior draws
  kernel <- kernel_choices[k]
  stan_fit_file <- paste0(wd, "code/simulations/results/normal/nonsep/stan_fit_", kernel, "_seed_", seed_value, ".rds")
  stan_fit <- readRDS(stan_fit_file)
  posterior <- rstan::extract(stan_fit)
  beta_samples <- posterior$export_beta
  
  # exact zero and near-zero
  prop_exact_zero[k] <- mean(beta_samples == 0)
  prop_near_zero[k]  <- mean(beta_samples < 1e-1)
}

# Create the table
separability_tbl <- data.frame(
  Kernel              = titles,
  Prop_Exact_Zero     = round(prop_exact_zero, 3),
  Prop_Effectively_0  = round(prop_near_zero,  3),
  stringsAsFactors    = FALSE
)

# Print to console
print(separability_tbl)

# Optionally save as CSV
write.csv(separability_tbl,
          file = paste0(wd, "code/simulations/results/separability_summary.csv"),
          row.names = FALSE)


#########
# Summarize max |fhat| by kernel

# compute max absolute fhat for each kernel
max_abs_fhat <- sapply(fhat_all, function(mat) {
  if (is.null(mat)) return(NA_real_)
  max(abs(mat), na.rm = TRUE)
})

# assemble into a data.frame
summary_tbl <- data.frame(
  Kernel             = titles,
  Max_Abs_fhat       = round(max_abs_fhat, 3),
  stringsAsFactors   = FALSE
)

# print to console
print(summary_tbl)

# optionally save to CSV
write.csv(summary_tbl,
          file = file.path(wd, "code/simulations/results/max_abs_fhat_summary.csv"),
          row.names = FALSE)


# compute max absolute fhat for each kernel
mean_abs_fhat <- sapply(fhat_all, function(mat) {
  if (is.null(mat)) return(NA_real_)
  mean(abs(mat), na.rm = TRUE)
})

# assemble into a data.frame
summary_tbl <- data.frame(
  Kernel             = titles,
  Mean_Abs_fhat       = round(mean_abs_fhat, 3),
  stringsAsFactors   = FALSE
)

# print to console
print(summary_tbl)

# optionally save to CSV
write.csv(summary_tbl,
          file = file.path(wd, "code/simulations/results/mean_abs_fhat_summary.csv"),
          row.names = FALSE)
