# Script to plot means of the simulated dataset for paper
# Corresponds to figure 8 in the paper

# Load required libraries
library(MASS)
library(tidyverse)
library(reshape2)
library(ggplot2)
library(cowplot)


wd = "/n/holylfs05/LABS/nethery_lab/Users/svega/gp_nonsep/"

# Source functions for simulations
source(paste0(wd,"code/simulations/code/0_functions.R"))

# Simulate data for each kernel
data_nonsep <- simulate_grid_data("gneiting", seed = 1, n_counties = 49, n_timepoints = 15, distribution = "poisson",
                                  spatial_lengthscale = 8, temporal_lengthscale = 1.75)
data_sep <- simulate_grid_data("sep", seed = 1, n_counties = 49, n_timepoints = 15, distribution = "poisson")
data_icm <- simulate_grid_data("ICM", seed = 1, n_counties = 49, n_timepoints = 15, distribution = "poisson")

# Filter for three consecutive time points
selected_timepoints <- c(1,5,10) # Adjust these indices if needed
data_nonsep_filtered <- data_nonsep %>% filter(time %in% selected_timepoints)
data_sep_filtered <- data_sep %>% filter(time %in% selected_timepoints)
data_icm_filtered <- data_icm %>% filter(time %in% selected_timepoints)

# Function to create a count matrix for a single time point
create_count_matrix <- function(data, timepoint) {
  subset_data <- data %>% filter(time == timepoint)
  matrix(subset_data$gp_sample, nrow = sqrt(nrow(subset_data)), byrow = FALSE) # Ensure correct dimensions
}

# Generate count matrices for each kernel and time point
matrices_nonsep <- lapply(selected_timepoints, function(t) create_count_matrix(data_nonsep_filtered, t))
matrices_sep <- lapply(selected_timepoints, function(t) create_count_matrix(data_sep_filtered, t))
matrices_icm <- lapply(selected_timepoints, function(t) create_count_matrix(data_icm_filtered, t))

# Function to plot a single heatmap with consistent color scale and axis ticks
plot_heatmap_from_matrix <- function(matrix_data, fill_limits, grid_coords) {
  melted_data <- melt(matrix_data)
  
  # Update melted data with actual grid coordinates
  melted_data$Var1 <- rep(grid_coords$x, each = length(grid_coords$y))
  melted_data$Var2 <- rep(grid_coords$y, times = length(grid_coords$x))
  
  # Set tick marks every 0.2
  ticks <- seq(0, 1, by = 0.2)
  
  ggplot(melted_data, aes(x = Var1, y = Var2, fill = value)) +
    geom_tile() +
    scale_fill_viridis_c(option = "C") +
    theme_minimal() +
    theme(
      axis.title.x = element_text(size = 12, margin = margin(t = 5)),
      axis.title.y = element_text(size = 12, margin = margin(r = 5)),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10),
      axis.ticks.x = element_line(),
      axis.ticks.y = element_line()
    ) +
    scale_x_continuous(
      name = "Longitude",
      expand = c(0, 0),
      breaks = ticks,
      labels = ticks
    ) +
    scale_y_continuous(
      name = "Latitude",
      expand = c(0, 0),
      breaks = ticks,
      labels = ticks
    ) +
    labs(fill = "GP Sample")
}


# Determine consistent color scales for each kernel
limits_nonsep <- range(unlist(matrices_nonsep))
limits_sep <- range(unlist(matrices_sep))
limits_icm <- range(unlist(matrices_icm))

# Generate spatial grid coordinates (assuming n_counties is a perfect square)
n_grid <- sqrt(49) # Adjust based on n_counties
grid_coords <- list(
  x = seq(0, 1, length.out = n_grid),
  y = seq(0, 1, length.out = n_grid)
)

# Create heatmaps for each kernel and time point
plots_nonsep <- lapply(matrices_nonsep, function(mat) plot_heatmap_from_matrix(mat, limits_nonsep, grid_coords))
plots_sep <- lapply(matrices_sep, function(mat) plot_heatmap_from_matrix(mat, limits_sep, grid_coords))
plots_icm <- lapply(matrices_icm, function(mat) plot_heatmap_from_matrix(mat, limits_icm, grid_coords))

# Combine heatmaps into rows for each kernel
row_nonsep <- plot_grid(plotlist = plots_nonsep, ncol = length(selected_timepoints), align = "h")
row_sep <- plot_grid(plotlist = plots_sep, ncol = length(selected_timepoints), align = "h")
row_icm <- plot_grid(plotlist = plots_icm, ncol = length(selected_timepoints), align = "h")

library(cowplot)

# 1. make one ggdraw() per label, centering it at x = 0.5
label_plots <- lapply(selected_timepoints, function(tp) {
  ggdraw() +
    draw_label(paste0("Time ", tp),
               fontface = "bold",
               x      = 0.425,    # center horizontally
               hjust  = 0.5) +  # exact centering
    theme(plot.margin = margin(0,0,0,0))
})

# 2. stitch those labels together, forcing equal widths
time_labels <- plot_grid(
  plotlist    = label_plots,
  ncol        = length(label_plots),
  rel_widths  = rep(1, length(label_plots)),  # each label chunk gets the same width
  align       = "h"
)

# 3. combine label row + your nonsep heatmaps
nonsep_with_labels <- plot_grid(
  time_labels,
  row_nonsep,
  ncol        = 1,
  rel_heights = c(0.1, 1),  # tweak the 0.1 to change space for labels
  align       = "v"
)

# Save plot
#ggsave(paste0(wd,"code/simulations/figures/GP_presentation_sim_gp_nonsep.pdf"), plot = nonsep_with_labels,
#       width = 12, height = 3)

icm_with_labels <- plot_grid(
  time_labels,
  row_icm,
  ncol        = 1,
  rel_heights = c(0.1, 1),  # tweak the 0.1 to change space for labels
  align       = "v"
)

# Save plot
#ggsave(paste0(wd,"code/simulations/figures/GP_presentation_sim_gp_ICM.pdf"), plot = icm_with_labels,
#       width = 12, height = 3)

sep_with_labels <- plot_grid(
  time_labels,
  row_sep,
  ncol        = 1,
  rel_heights = c(0.1, 1),  # tweak the 0.1 to change space for labels
  align       = "v"
)

# Save plot
#ggsave(paste0(wd,"code/simulations/figures/GP_presentation_sim_gp_sep.pdf"), plot = sep_with_labels,
#       width = 12, height = 3)




# Add row labels for kernel types
final_plot <- plot_grid(
  ggdraw() + draw_label("Separable \n ICM-RBF DGP", angle = 90),
  row_icm,
  ggdraw() + draw_label("Separable \n RBF-RBF DGP", angle = 90),
  row_sep,
  ggdraw() + draw_label("Nonseparable \n Gneiting DGP", angle = 90),
  row_nonsep,
  
  
  ncol = 2,
  rel_widths = c(0.1, 1)
)


# Add column labels for time points
time_labels <- plot_grid(
  ggdraw() + draw_label("Time 1"),
  ggdraw() + draw_label("Time 5"),
  ggdraw() + draw_label("Time 10"),
  
  ncol = length(selected_timepoints),
  rel_widths = c(1 / length(selected_timepoints), 
                 rep(1 / length(selected_timepoints), length(selected_timepoints) - 1))
)


final_plot_with_labels <- plot_grid(
  plot_grid(NULL, time_labels, NULL, ncol = 3, rel_widths = c(.06, .8, 0.03)),  # Time labels only over heatmaps
  final_plot,
  ncol = 1,
  rel_heights = c(0.1, 1)
)

################################################
## Figure 8: Plot GP spatial domain over time ##
################################################

# Save plot
pdf(paste0(wd,"code/simulations/figures/figure8_spatial_domain.pdf"),
    paper = 'special', width = 10, height = 7)


# Display the final plot
print(final_plot_with_labels)

dev.off()

