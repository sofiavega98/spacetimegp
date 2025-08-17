# Script to analyze results from 2*.R

# Load libraries
library(data.table)
library(tidyverse)
library(rstan)
library(patchwork)
library(tigris)    # for county & state shapes
library(sf)
library(patchwork)
#library(dplyr)
library(ggplot2)
library(ggthemes)
library(nhdplusTools)  # for storms


# Specify tropical storm of interest
TS <- "katrina"

project_path <- "/n/dominici_nsaph_l3/Lab/projects/tc-mortality-mtgp/"

katrina_ICM <- readRDS(paste0(project_path,"results/katrina_ICM_FE.rds"))
katrina_sep <- readRDS(paste0(project_path,"results/katrina_sep_FE.rds"))
katrina_nonsep <- readRDS(paste0(project_path,"results/katrina_nonsep_FE.rds"))

# Load data
load(paste0(project_path,"data/katrina.Rdata"))
data<-setDT(data)
data<-data[order(data$fips,data$time)]

# Set path for results
tables_path <- paste0(project_path,"tables/")
figures_path <- paste0(project_path,"figures/")

###################################
## Get indices of treated values ##
###################################

# Treated indices
treated_ind <- which(data$exposed == 1)

# Treated fips
trt_fips<- as.character(data[exposed==1,fips])

# Treated indices for treated fips at all time points
treated_ind_all <- which(data$fips %in% trt_fips)

# Export ICM results
post_samp <-rstan::extract(katrina_ICM ) # posterior samples 
f_samples_ICM <- post_samp$f_samples # Extract f and store results

# Export Separable results
post_samp <-rstan::extract(katrina_sep ) # posterior samples 
f_samples_sep <- post_samp$f_samples # Extract f and store results

# Export nonseparable results
post_samp <-rstan::extract(katrina_nonsep ) # posterior samples 
f_samples_nonsep <- post_samp$f_samples # Extract f and store results

# Turn into a 2D matrix
to_2D <- function(Y_pred){
  # First, calculate the new dimensions
  n_rows <- dim(Y_pred)[1]  # 500
  n_cols <- prod(dim(Y_pred)[-1])  # 10 * 882
  
  # Reshape the array
  # county 1 time 1, county 1 time 2, ....
  Y_pred_2d <- matrix(Y_pred, nrow = n_rows, ncol = n_cols, byrow=F)
  
  # Return
  return(Y_pred_2d)
}


Y_pred_2d_ICM <- to_2D(f_samples_ICM) 
Y_pred_2d_sep <- to_2D(f_samples_sep) 
Y_pred_2d_nonsep <- to_2D(f_samples_nonsep) 

##########################
## Table S1: Rhat Table ##
##########################
ICM_summary <- summary(katrina_ICM, pars = c("f_samples"))$summary[treated_ind,]
rhat_ICM <- mean(ICM_summary[,"Rhat"])

sep_summary <- summary(katrina_sep, pars = c("f_samples"))$summary[treated_ind,]
rhat_sep <- mean(sep_summary[,"Rhat"])

# Use the posterior package since so many parameters in the nonsep output
f_samples_array <- rstan::extract(katrina_nonsep, pars = "f_samples")
# f_samples_array is 3D: [iterations, chains, parameters]

# compute Rhat using `posterior` or `coda` instead
library(posterior)
draws <- posterior::as_draws_array(f_samples_array)
# Dimensions: iterations x chains x parameters
treated_draws <- draws[, , treated_ind]  # dims: iterations x chains x #treated
rhat_vec <- apply(treated_draws, 3, rhat)
rhat_nonsep <- mean(sep_summary[,"Rhat"])

df <- data.frame(
  Model = c("Separable ICM-RBF", "Separable RBF-RBF", "Nonseparable Gneiting"),
  Rhat = c(rhat_ICM, rhat_sep, rhat_nonsep)
)

colnames(df) <- c("Model", "R-hat")

library(xtable)
latex_table <- xtable(df, 
                      caption = "R-hat values for each model. R-hat values close to one suggest convergence.",
                      label = "tab:rhat",
                      digits = c(0, 0, 2))


print(latex_table, file = paste0(tables_path,"tableS1_rhat_",TS,".tex"), include.rownames = FALSE)


############################
## Figure S3: Trace Plots ##
############################
trace_plot_avg_county <- function(stan_fit, param = "f_samples", time_index = 1, num_counties = NULL, title = NULL) {
  
  # Extract posterior samples: [iter, time, county]
  f <- rstan::extract(stan_fit, pars = param)[[param]]
  
  iterations <- dim(f)[1]
  
  if (is.null(num_counties)) {
    stop("Please specify the number of counties.")
  }
  
  # Average across counties at specified time index
  f_avg <- apply(f[, time_index, ], 1, mean)
  
  # Use custom title if provided, else default
  if (is.null(title)) {
    title <- paste("Trace Plot: Average Over Counties at Time", time_index)
  }
  
  # Plot
  df <- data.frame(iteration = 1:iterations, avg_value = f_avg)
  ggplot(df, aes(x = iteration, y = avg_value)) +
    geom_line(alpha = 0.8) +
    labs(
      #title = title,
      x = "Iteration",
      y = "Posterior Mean"
    ) + 
    theme_minimal() +
    theme(
      axis.title.x = element_text(size = 15),
      axis.title.y = element_text(size = 15),
      axis.text.x    = element_text(size = 14),    # ← tick labels on x
      axis.text.y    = element_text(size = 14)     # ← tick labels on y
    )
}


TP_ICM <- trace_plot_avg_county(katrina_ICM, "f_samples", 10, 78, title = "Separable ICM-RBF Trace Plot: Average Over Counties at Time 10" )
TP_sep <- trace_plot_avg_county(katrina_sep, "f_samples", 10, 78, title = "Separable RBF-RBF Trace Plot: Average Over Counties at Time 10" )
TP_nonsep <- trace_plot_avg_county(katrina_nonsep, "f_samples", 10, 78, title = "Nonseparable Gneiting Trace Plot: Average Over Counties at Time 10" )



# add bold titles to each plot
p1 <- TP_ICM +
  labs(title = "Separable ICM-RBF") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

p2 <- TP_sep +
  labs(title = "Separable RBF-RBF") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

p3 <- TP_nonsep +
  labs(title = "Nonseparable Gneiting") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

# combine side by side
p <- (p1 | p2 | p3) + 
  plot_layout(ncol = 3, widths = c(1,1,1)) +
  plot_annotation(
    theme = theme(plot.margin = margin(5,5,5,5))
  )

# Save to files
ggsave(paste0(figures_path,"figureS3_TP_all.png"), plot = p,
       width = 12, height = 4)


###################################
## Table 3: Aggregated ATT Table ##
###################################
# Function for aggregate ATT
get_agg_ATT <- function(Mu_trt,Y1,pop_trt) {
  
  # Convert to rates
  Mu_trt_rate <- 100000 * sweep(Mu_trt, 2, pop_trt, "/" )
  Y1_rate <- 100000 * Y1/pop_trt
  
  # Get an ATT for each MCMC iteration
  ATT_vec <- rowMeans(-1*sweep(Mu_trt_rate, 2, Y1_rate, "-")) #ATT= Y1-Y0 = -1*(Y0-Y1)
  
  # Get median of MCMC ATT
  ATT <- median(ATT_vec)
  
  # Get 95% CI
  CI <- quantile(ATT_vec, probs = c(.025,.975),na.rm = TRUE)
  
  return(list(ATT_vec = ATT_vec, ATT = ATT, CI = c(CI)))
}


att_list_ICM <- get_agg_ATT(Y_pred_2d_ICM[,treated_ind], data$deaths[treated_ind], data$allmed_denom[treated_ind])
att_list_sep <- get_agg_ATT(Y_pred_2d_sep[,treated_ind], data$deaths[treated_ind], data$allmed_denom[treated_ind])
att_list_nonsep <- get_agg_ATT(Y_pred_2d_nonsep[,treated_ind], data$deaths[treated_ind], data$allmed_denom[treated_ind])

# Summarize
summary(att_list_ICM$ATT_vec)
summary(att_list_sep$ATT_vec)
summary(att_list_nonsep$ATT_vec)

# Create and save table
# Extract summary stats
att_summary <- data.frame(
  Model = c("ICM", "Separable","Nonseparable"),
  ATT = c(att_list_ICM$ATT, att_list_sep$ATT,att_list_nonsep$ATT),
  CI_Lower = c(att_list_ICM$CI[1], att_list_sep$CI[1], att_list_nonsep$CI[1]),
  CI_Upper = c(att_list_ICM$CI[2], att_list_sep$CI[2], att_list_sep$CI[2])
)

# Optional: format CI as a single string column
att_summary$CI <- sprintf("(%.1f, %.1f)", att_summary$CI_Lower, att_summary$CI_Upper)

# Final table to export
att_table <- att_summary[, c("Model", "ATT", "CI")]


# Create LaTeX table
latex_table <- xtable(att_table, 
                      caption = "Overall ATT and 95\\% Credible Intervals",
                      label = "tab:att_summary",
                      digits = c(0, 0, 1, 0))

# Save to .tex file
print(latex_table, file = paste0(tables_path,"table3_att_summary_table_",TS,".tex"), include.rownames = FALSE)


#######################################################
## Additional figures: Plot ATT over time Separately ##
#######################################################

compute_and_plot_att <- function(Y_obs, Y_cf, time, pop_trt, title = "ATT Over Time") {
  # Inputs:
  # Y_obs: [n_trt x T] observed counts for treated units
  # Y_cf: [n_draws x (n_trt * T)] MCMC counterfactual predictions
  # time: vector of time points (length T)
  # pop_trt: vector of population sizes for treated units (length n_trt)
  
  # Dimensions
  n_draws <- nrow(Y_cf)
  n_trt <- length(pop_trt)
  T <- length(time)
  
  # Reshape Y_cf into [n_draws x n_trt x T]
  Y_cf_array <- array(Y_cf, dim = c(n_draws, n_trt, T))
  
  # Convert observed to rates
  Y_obs_rate <- matrix(100000 * Y_obs/pop_trt, nrow = n_trt, ncol = T, byrow=T) #[n_trt x T]
  
  
  # ATT samples: [n_draws x T]
  ATT_samples <- matrix(NA, nrow = n_draws, ncol = T)
  
  for (t in 1:T) {
    Y_cf_rate_t <- 100000 * sweep(Y_cf_array[,,t], 2, pop_trt, "/")  # [n_draws x n_trt]
    ATT_samples[,t] <- rowMeans(Y_obs_rate[,t] - Y_cf_rate_t)        # ATT = Y1 - Y0
  }
  
  # Summarize ATT draws per time point
  att_median <- apply(ATT_samples, 2, median)
  att_lower <- apply(ATT_samples, 2, quantile, probs = 0.025)
  att_upper <- apply(ATT_samples, 2, quantile, probs = 0.975)
  
  # Data frame for plotting
  att_df <- data.frame(
    time = time,
    att = att_median,
    lower = att_lower,
    upper = att_upper
  )
  
  # Plot with ggplot2
  library(ggplot2)
  p <- ggplot(att_df, aes(x = time, y = att)) +
    geom_line(color = "darkblue", size = 1) +
    geom_point(color = "darkblue", size = 2) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "darkblue", alpha = 0.2) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(
      x = "Time",
      y = "ATT per 100,000"
    ) +
    theme_minimal() +
    theme(
      axis.title.x = element_text(size = 15),
      axis.title.y = element_text(size = 15),
      axis.text.x    = element_text(size = 14),    # ← tick labels on x
      axis.text.y    = element_text(size = 14)     # ← tick labels on y
    )
  
  return(p)
}


att_ICM <- compute_and_plot_att(data$deaths[treated_ind_all], Y_pred_2d_ICM[,treated_ind_all], unique(data$time), data$allmed_denom[treated_ind_all], title = "ATT Over Time for Separable ICM-RBF Model") 
att_sep <- compute_and_plot_att(data$deaths[treated_ind_all], Y_pred_2d_sep[,treated_ind_all], unique(data$time), data$allmed_denom[treated_ind_all], title = "ATT Over Time for Separable RBF-RBF Model") 
att_nonsep <- compute_and_plot_att(data$deaths[treated_ind_all], Y_pred_2d_nonsep[,treated_ind_all], unique(data$time), data$allmed_denom[treated_ind_all], title = "ATT Over Time for Nonseparable Gneiting Model") 

# Save to files
#ggsave(paste0(figures_path,"att_ICM_",TS,".png"), plot = att_ICM, width = 8, height = 6, dpi = 300)
#ggsave(paste0(figures_path,"att_sep_",TS,".png"), plot = att_sep, width = 8, height = 6, dpi = 300)
#ggsave(paste0(figures_path,"att_nonsep_",TS,".png"), plot = att_nonsep, width = 8, height = 6, dpi = 300)

###########################################
## Figure 9: Plot ATT plots side by side ##
###########################################


# add bold titles to each plot
p1 <- att_ICM +
  labs(title = "Separable ICM-RBF") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

p2 <- att_sep +
  labs(title = "Separable RBF-RBF") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

p3 <- att_nonsep +
  labs(title = "Nonseparable Gneiting") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18))

# combine side by side
p <- (p1 | p2 | p3) + 
  plot_layout(ncol = 3, widths = c(1,1,1)) +
  plot_annotation(
    theme = theme(plot.margin = margin(5,5,5,5))
  )
ggsave(paste0(figures_path,"figure9_att_all.png"), plot = p,
       width = 12, height = 4)

###################################
# Figure S1: Plot map of counties #
###################################

# 1. Counties & clip to your new bbox
all_cty <- counties(cb = TRUE, year = 2020) %>% st_transform(4326)
east_bb <- st_as_sfc(st_bbox(c(xmin = -95, xmax = -75, ymin = 24, ymax = 40),
                             crs = st_crs(all_cty)))
cty_east <- st_intersection(all_cty, east_bb)

# 2. Join your exposure flag
cty_east <- cty_east %>%
  mutate(fips = GEOID) %>%
  left_join(data %>% select(fips, exposed) %>% distinct(), by = "fips")

# 3. Katrina track from storms
katrina <- storms %>%
  filter(name == "Katrina", year == 2005) %>%
  arrange(month, day, hour)
k_pts  <- st_as_sf(katrina, coords = c("long","lat"), crs = 4326)
k_line <- k_pts %>% summarise(do_union = FALSE) %>% st_cast("LINESTRING")

# 4. Plot
map <- ggplot() +
  # counties: fill by exposed/control, black borders
  geom_sf(data = cty_east,
          aes(fill = factor(exposed)),
          color = "black", size = 0.1) +
  scale_fill_manual(
    name        = "Treatment",
    values      = c(
      "0" = "#1F78B4",  # deeper blue for controls
      "1" = "#FF8C00"   # orange for exposed
    ),
    labels      = c("Control", "Exposed"),
    na.value    = "white",
    na.translate= FALSE
  ) +
  # Katrina track
  geom_sf(data = k_line, color = "darkred", size = 1) +
  # state borders, thick & black
  geom_sf(data = states(cb = TRUE) %>% 
            st_transform(4326) %>% 
            st_intersection(east_bb),
          fill = NA, color = "black", size = 0.6) +
  coord_sf(xlim = c(-95, -75), ylim = c(24, 40), expand = FALSE) +
  labs(
    #title    = "Katrina-Impact vs. Control Counties",
    #subtitle = "White = out-of-sample, Blue = Control, Orange = Exposed"
  ) +
  theme_minimal(base_family = "Helvetica") +
  theme(
    panel.background   = element_rect(fill = "white", color = NA),
    panel.grid.major   = element_blank(),   # remove major grid
    panel.grid.minor   = element_blank(),   # remove minor grid
    axis.text          = element_blank(),
    axis.ticks         = element_blank(),
    axis.title         = element_blank(),
    legend.position    = c(0.85, 0.25)
  )

ggsave(paste0(figures_path,"figureS1_county_map.pdf"), plot = map,
       width = 7, height = 6)



#------------------------------------------------------------------------------------------------

# Additional figures not used in the paper

############################
## Raw vs Estimated Plots ##
############################
# Comparing Raw Treated Average Rate with Estimated Posterior Average Rate
raw_v_est_plot <- function(data, pop_trt, mu_matrix_l, n_trt, m, Y1, title = "Raw vs Estimated Rates") {
  # data: treated counties outcomes for all time points
  # pop_trt: treated counties populatons for all time points
  # mu_matrix_l: treated counties predicted outcomes for all time points for all MCMC samples
  # n_trt: number of treated counties
  # m: number of time points
  # Y1: treated counties outcomes for all time points
  library(ggplot2)
  
  full_time <- unique(data$time)
  
  # Posterior mean rates
  post_Mu_trt_rate_l <- 100000 * sweep(mu_matrix_l, 2, pop_trt, "/")
  post_Mu_trt_avg_rate_l <- colMeans(post_Mu_trt_rate_l)
  post_Mu_trt_matrix <- matrix(post_Mu_trt_avg_rate_l, nrow = n_trt, ncol = m, byrow = TRUE)
  
  post_mean <- colMeans(post_Mu_trt_matrix, na.rm = TRUE)
  post_lower <- apply(post_Mu_trt_matrix, 2, quantile, probs = 0.05, na.rm = TRUE)
  post_upper <- apply(post_Mu_trt_matrix, 2, quantile, probs = 0.95, na.rm = TRUE)
  
  post_df <- data.frame(
    time = full_time,
    mean = post_mean,
    lower = post_lower,
    upper = post_upper,
    type = "Estimated"
  )
  
  # Raw observed rates
  raw_rate <- 100000 * Y1 / pop_trt
  raw_matrix <- matrix(raw_rate, nrow = n_trt, ncol = m, byrow = TRUE)
  
  raw_mean <- colMeans(raw_matrix, na.rm = TRUE)
  raw_lower <- apply(raw_matrix, 2, quantile, probs = 0.05, na.rm = TRUE)
  raw_upper <- apply(raw_matrix, 2, quantile, probs = 0.95, na.rm = TRUE)
  
  raw_df <- data.frame(
    time = full_time,
    mean = raw_mean,
    lower = raw_lower,
    upper = raw_upper,
    type = "Observed"
  )
  
  # Combine data
  to_plot <- rbind(post_df, raw_df)
  
  # Custom colors: blue for observed, red for estimated
  custom_colors <- c("Observed" = "blue", "Estimated" = "red")
  
  # Plot
  p <- ggplot(to_plot, aes(x = time, y = mean, color = type, fill = type)) +
    geom_line(size = 1) +
    geom_point(size = 2) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
    #geom_hline(yintercept = 0, linetype = "dashed") +
    labs(
      title = title,
      x = "Time",
      y = "Rate per 100,000",
      color = "",
      fill = ""
    ) +
    scale_color_manual(values = custom_colors) +
    scale_fill_manual(values = custom_colors) +
    theme_minimal()
  
  return(p)
}


raw_v_est_ICM <- raw_v_est_plot(data[treated_ind_all,], data$allmed_denom[treated_ind_all], Y_pred_2d_ICM[,treated_ind_all], length(trt_fips), 10, data$deaths[treated_ind_all], title = "Raw Treated Average Rate vs. Estimated Posterior Average Rate \nfor Separable ICM-RBF Model")
raw_v_est_sep <- raw_v_est_plot(data[treated_ind_all,], data$allmed_denom[treated_ind_all], Y_pred_2d_sep[,treated_ind_all],  length(trt_fips), 10, data$deaths[treated_ind_all], title = "Raw Treated Average Rate vs. Estimated Posterior Average Rate \nfor Separable RBF-RBF Model")
raw_v_est_nonsep <- raw_v_est_plot(data[treated_ind_all,], data$allmed_denom[treated_ind_all], Y_pred_2d_nonsep[,treated_ind_all],  length(trt_fips), 10, data$deaths[treated_ind_all], title = "Raw Treated Average Rate vs. Estimated Posterior Average Rate \nfor Nonseparable Gneiting Model")

# Save to files
ggsave(paste0(figures_path,"raw_v_est_ICM_",TS,".png"), plot = raw_v_est_ICM, width = 8, height = 5, dpi = 300)
ggsave(paste0(figures_path,"raw_v_est_sep_",TS,".png"), plot = raw_v_est_sep, width = 8, height = 5, dpi = 300)
ggsave(paste0(figures_path,"raw_v_est_nonsep_",TS,".png"), plot = raw_v_est_nonsep, width = 8, height = 5, dpi = 300)

########################################################
## Raw vs Estimated Difference Plots for All Counties ##
########################################################
raw_v_est_diff_plot <- function(data, pop_trt, mu_matrix_l, treated, n_trt, m, Y1, title = NULL) {
  # data: treated counties outcomes for all time points
  # pop_trt: treated counties populatons for all time points
  # mu_matrix_l: treated counties predicted outcomes for all time points for all MCMC samples
  # treated: treated fips
  # n_trt: number of treated counties
  # m: number of time points
  # Y1: treated counties outcomes for all time points
  
  full_time <- unique(data$time)
  
  # Compute rates
  raw_rate <- 100000 * Y1 / pop_trt
  est_rate <- 100000 * sweep(mu_matrix_l, 2, pop_trt, "/")
  
  # Average estimated rate per posterior sample (mean across draws)
  est_rate_mean <- colMeans(est_rate)  # vector of length n_trt * m
  est_matrix <- matrix(est_rate_mean, nrow = n_trt, ncol = m, byrow = TRUE)  # [county x time]
  
  # Reshape raw rates similarly
  raw_matrix <- matrix(raw_rate, nrow = n_trt, ncol = m, byrow = TRUE)       # [county x time]
  
  # Compute difference: raw - estimated
  diff_matrix <- raw_matrix - est_matrix
  
  # Build long-format data for plotting
  plot_df <- data.frame(
    time = rep(full_time, times = n_trt),
    County = rep(treated, each = m),
    difference = as.vector(t(diff_matrix))
  )
  
  # Plot
  library(ggplot2)
  p <- ggplot(plot_df, aes(x = time, y = difference, color = County, group = County)) +
    geom_line() +
    labs(
      title = title,
      y = "Raw - Estimated Rate per 100,000",
      x = "Time"
    ) +
    theme_minimal()
  
  print(p)
}

raw_v_est_diff_ICM <- raw_v_est_diff_plot(data[treated_ind_all,], data$allmed_denom[treated_ind_all], Y_pred_2d_ICM[,treated_ind_all], trt_fips, length(trt_fips), 10, data$deaths[treated_ind_all], title = "Difference Between Raw and Estimated Rates for Separable ICM-RBF Model")
raw_v_est_diff_sep <- raw_v_est_diff_plot(data[treated_ind_all,], data$allmed_denom[treated_ind_all], Y_pred_2d_sep[,treated_ind_all], trt_fips, length(trt_fips), 10, data$deaths[treated_ind_all], title = "Difference Between Raw and Estimated Rates for Separable RBF-RBF Model")
raw_v_est_diff_nonsep <- raw_v_est_diff_plot(data[treated_ind_all,], data$allmed_denom[treated_ind_all], Y_pred_2d_nonsep[,treated_ind_all], trt_fips, length(trt_fips), 10, data$deaths[treated_ind_all], title = "Difference Between Raw and Estimated Rates for Nonseparable Model")

# Save to files
ggsave(paste0(figures_path,"raw_v_est_diff_ICM_",TS,".png"), plot = raw_v_est_diff_ICM, width = 8, height = 6, dpi = 300)
ggsave(paste0(figures_path,"raw_v_est_diff_sep_",TS,".png"), plot = raw_v_est_diff_sep, width = 8, height = 6, dpi = 300)

