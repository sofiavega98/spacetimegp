# Explore gneiting kernel
############################

library(ggplot2)
library(dplyr)

# 1. Gneiting covariance (unchanged)
gneiting_cov <- function(h, u,
                         a, c, alpha, beta, gamma,
                         d = 2, sigma2 = 1) {
  #a = 1/lengthscale_time
  #c = 1/lengthscale_space
  psi_u <- 1/a * u^(2*alpha) + 1
  space <- exp(-1/c * h^(2*gamma) / psi_u^(beta * gamma))
  time  <- 1 / psi_u^(beta * d / 2)
  sigma2 * space * time
}

# 2. Base hyper-parameters
base_params <- list(a = 0.9, c = 0.9, alpha = 1.0, beta = 1.0, gamma = 1.0)

# 3. Sweep grids for a, c, alpha, gamma
param_grids <- list(
  a     = seq(0.1, 2.0, length.out = 100),
  c     = seq(0.1, 2.0, length.out = 100),
  alpha = seq(0.1, 1.0, length.out = 100),
  gamma = seq(0.1, 1.0, length.out = 100)
)

# 4. New distance grid:
h_max <- sqrt(2)   # ≈1.414214
h_vals <- seq(0, h_max, length.out = 5)
u_vals <- seq(0, 1,    length.out = 5)
distances <- expand.grid(h = h_vals, u = u_vals)

# 5. Build long df
df <- bind_rows(
  lapply(names(param_grids), function(param_name) {
    sweep_vals <- param_grids[[param_name]]
    bind_rows(
      lapply(seq_len(nrow(distances)), function(i) {
        h0 <- distances$h[i]
        u0 <- distances$u[i]
        covs <- sapply(sweep_vals, function(v) {
          args <- modifyList(base_params, setNames(list(v), param_name))
          do.call(gneiting_cov, c(list(h = h0, u = u0), args))
        })
        data.frame(
          hyper_param = param_name,
          value       = sweep_vals,
          covariance  = covs,
          h           = round(h0,2),
          u           = u0
        )
      })
    )
  })
)

# 6. Custom strip‐labels
hyper_labels <- c(
  a     = "a (time-scale)",
  c     = "c (space-scale)",
  alpha = "alpha (time smoothness)",
  gamma = "gamma (space smoothness)"
)
u_labeller <- function(x) paste0("u=", x)

# 7. Plot: rows = u, cols = hyper_param, color = h
# 7. Plot: rows = u, cols = hyper_param, color = h
param_comp <- ggplot(df, aes(x = value, y = covariance, color = factor(h))) +
  geom_line(size = 1) +
  facet_grid(
    rows   = vars(u),
    cols   = vars(hyper_param),
    scales = "free_x",
    labeller = labeller(
      hyper_param = as_labeller(hyper_labels),
      u = u_labeller
    )
  ) +
  scale_color_discrete(name = "h") +
  labs(
    x = "Hyper-parameter value",
    y = "Gneiting covariance k(h,u)"
  ) +
  theme_minimal() +
  theme(
    strip.placement      = "outside",
    strip.text.y.left    = element_blank(),         # drop left‐side strips
    strip.text.y.right   = element_text(angle = 0, hjust = 1),
    legend.position      = "bottom"
  )

param_comp
wd <- getwd()
ggsave(paste0(wd, "/code/kernel_demo/figures/figureS2_parameter_comparison_full.pdf"), plot = param_comp,
       width = 10, height = 10) 

