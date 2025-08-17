# Script to create functional boxplots 

# ---------------------------------------------------------------------
# Script: est_functional_boxplots.R
# Purpose: Estimate and visualize functional boxplots of f̂ₕ(u) for different kernels
#          using Stan posterior parameters and simulated data
#          Also summarizes separability and f̂ₕ(u) statistics
# ---------------------------------------------------------------------

# ---------------------------------------------------------------------
# Load Required Libraries
# ---------------------------------------------------------------------
library(dplyr)      # Data manipulation
library(tidyr)      # Data tidying
library(fda)        # For fbplot (functional boxplot)
library(geosphere)  # For distance calculations

project_path <- "/n/dominici_nsaph_l3/Lab/projects/tc-mortality-mtgp/"

# ---------------------------------------------------------------------
# Define Gneiting Covariance Function
# ---------------------------------------------------------------------
#' Gneiting Covariance Function
#' 
#' @param h Spatial distance
#' @param u Temporal lag
#' @param sigma2 Variance parameter
#' @param beta, alpha, gamma, a, c Kernel parameters
#' @return Covariance value
#' @examples
#' gneiting_cov(0.1, 2, 1, 1, 1, 1, 0.9, 3)
gneiting_cov <- function(h, u, sigma2, beta, alpha, gamma, a, c) {
  denom <- 1/a * abs(u)^(2 * alpha) + 1
  cov <- sigma2 / denom^(beta / 2) * exp(-1/c * abs(h)^(2 * gamma) / denom^(beta * gamma))
  return(cov)
}

# ---------------------------------------------------------------------
# Parametric f̂ₕ(u) Estimator Using Stan Parameters
# ---------------------------------------------------------------------
#' Estimate f̂ₕ(u) from Stan posterior parameters
#' 
#' @param data Data frame with county_id
#' @param n_timepoints Number of time points
#' @param H Matrix of spatial distances
#' @param sigma2, beta, alpha, gamma, a, c Kernel parameters
#' @param max_u Maximum temporal lag to compute
#' @return Matrix of f̂ₕ(u) values (columns: county pairs, rows: lags)
#' @details Computes f̂ₕ(u) = C(h,u)/C(h,0) - C(0,u)/C(0,0) for each county pair
estimate_fhat_from_data_parametric <- function(data, n_timepoints, H,
                                               sigma2, beta, alpha, gamma, a, c,
                                               max_u = NULL) {
  if (is.null(max_u)) max_u <- n_timepoints - 1
  counties <- sort(unique(data$fips))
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



# Load libraries
library(data.table)
library(tidyverse)
library(rstan)

# Specify tropical storm of interest
TS <- "katrina"

katrina_nonsep <- readRDS(paste0(project_path,"results/katrina_nonsep_FE.rds"))

# Load data
load(paste0(project_path,"data/katrina.Rdata"))


data<-setDT(data)
data<-data[order(data$fips,data$time)]

# Set path for results
tables_path <- paste0(project_path,"tables/")
figures_path <- paste0(project_path,"figures/")


posterior <- rstan::extract(katrina_nonsep)

# Extract posterior medians for kernel parameters
sigma2 <- median(posterior$export_sigma_global^2)
beta   <- median(posterior$export_beta)
alpha  <- median(posterior$export_alpha)
gamma  <- median(posterior$export_gamma)
a      <- median(posterior$export_lengthscale_time)
c      <- median(posterior$export_lengthscale_space)

max_u <- 14

# Compute spatial distance matrix H 
coords <- unique(data[, c("fips", "lon", "lat")])
H <- distm(coords[, c("lon", "lat")], fun = distHaversine) / 1609.34  # meters → miles

# Estimate f̂ₕ(u) matrix for this kernel
fhat_matrix <- estimate_fhat_from_data_parametric(data,
                                                  n_timepoints,
                                                  H,
                                                  sigma2, beta, alpha, gamma, a, c,
                                                  max_u = max_u)

y_range <- range(fhat_matrix, na.rm = TRUE)


png(paste0(project_path,"figures/figureS4_fbplot.png"), width = 800, height = 600)

# Plot your functional boxplot
fbplot(fit = fhat_matrix,
       x = 0:max_u,
       xlab = "Temporal Lag (u)",
       ylab = expression(hat(f)[h](u)),
       ylim = y_range)

# Add a reference line
abline(h = 0, col = "red", lty = 2)

# Close the device
dev.off()


