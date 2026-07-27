# continuous response surface model using Generalized Additive Models (GAMs) and tensor product splines.

library(mgcv)     
library(ggplot2)
library(dplyr)

# ---------------------------------------------------------
# STEP 1: Simulate Uniformly Distributed Data
# ---------------------------------------------------------
set.seed(123)
n_obs <- 45

# Using uniform distribution to simulate a space-filling continuous trial
dose <- runif(n_obs, min = 1, max = 10)
frequency <- runif(n_obs, min = 1, max = 30)

true_effect <- 5 * log(dose + 1) - 0.1 * frequency 
true_cost   <- 0.2 * dose^1.5 + 20 / frequency

observed_effect <- true_effect + rnorm(n_obs, sd = 0.5)
observed_cost   <- true_cost + rnorm(n_obs, sd = 1.0)

raw_data <- data.frame(dose, frequency, observed_effect, observed_cost)

# ---------------------------------------------------------
# STEP 2: Fit Models with Increased Smoothing Penalty
# ---------------------------------------------------------
# Adding gamma = 1.4 forces the spline to penalize wiggliness more heavily
cost_model   <- gam(observed_cost ~ te(dose, frequency, k = c(4, 4)), 
                    data = raw_data, gamma = 1.4)
effect_model <- gam(observed_effect ~ te(dose, frequency, k = c(4, 4)), 
                    data = raw_data, gamma = 1.4)

# ---------------------------------------------------------
# STEP 3: Create Grids for Both Dimensions
# ---------------------------------------------------------
fixed_doses   <- c(2, 4, 6, 8, 10)
grid_freq     <- seq(1, 30, length.out = 100)
grid_fix_dose <- expand.grid(dose = fixed_doses, frequency = grid_freq)

fixed_freqs   <- c(7, 14, 21, 28)
grid_dose     <- seq(1, 10, length.out = 100)
grid_fix_freq <- expand.grid(dose = grid_dose, frequency = fixed_freqs)

process_grid <- function(grid) {
  far_idx <- exclude.too.far(grid$dose, grid$frequency, 
                             raw_data$dose, raw_data$frequency, dist = 0.25)
  
  grid$fit_cost   <- predict(cost_model, newdata = grid)
  grid$fit_effect <- predict(effect_model, newdata = grid)
  
  grid$fit_cost[far_idx]   <- NA
  grid$fit_effect[far_idx] <- NA
  return(grid)
}

grid_fix_dose <- process_grid(grid_fix_dose)
grid_fix_freq <- process_grid(grid_fix_freq)

# ---------------------------------------------------------
# STEP 4: Calculate Incremental Values
# ---------------------------------------------------------
baseline_scenario <- data.frame(dose = 1, frequency = 30)
baseline_cost     <- predict(cost_model, newdata = baseline_scenario)
baseline_effect   <- predict(effect_model, newdata = baseline_scenario)

wtp <- 5 

calc_incremental <- function(grid) {
  grid %>%
    mutate(
      delta_cost   = fit_cost - as.numeric(baseline_cost),
      delta_effect = fit_effect - as.numeric(baseline_effect),
      nmb          = (delta_effect * wtp) - delta_cost
    ) %>%
    filter(!is.na(nmb))
}

grid_fix_dose <- calc_incremental(grid_fix_dose) %>% arrange(dose, frequency)
grid_fix_freq <- calc_incremental(grid_fix_freq) %>% arrange(frequency, dose)

raw_data <- raw_data %>%
  mutate(
    delta_cost   = observed_cost - as.numeric(baseline_cost),
    delta_effect = observed_effect - as.numeric(baseline_effect)
  )

all_points <- bind_rows(grid_fix_dose, grid_fix_freq)
optimal_strategy <- all_points[which.max(all_points$nmb), ]

# ---------------------------------------------------------
# STEP 5: Extract Endpoints for Direct Labeling
# ---------------------------------------------------------
labels_dose <- grid_fix_dose %>%
  group_by(dose) %>%
  filter(delta_effect == max(delta_effect)) %>%
  ungroup()

labels_freq <- grid_fix_freq %>%
  group_by(frequency) %>%
  filter(delta_cost == max(delta_cost)) %>%
  ungroup()

# ---------------------------------------------------------
# STEP 6: Plot Smoothed Mesh Trajectories with Uniform Data
# ---------------------------------------------------------
p <- ggplot() +
  expand_limits(x = 0, y = 0) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
  
  geom_abline(intercept = 0, slope = wtp, linetype = "dotted", color = "red", linewidth = 1) +
  
  # Raw Trial Data Points (uniformly distributed)
  geom_point(data = raw_data, aes(x = delta_effect, y = delta_cost), 
             fill = "lightblue", color = "black", shape = 21, size = 2.5, alpha = 0.8) +
  
  geom_path(data = grid_fix_dose, aes(x = delta_effect, y = delta_cost, group = dose, color = as.factor(dose)), 
            linewidth = 1, linetype = "solid", alpha = 0.8) +
  
  geom_path(data = grid_fix_freq, aes(x = delta_effect, y = delta_cost, group = frequency), 
            linewidth = 1, linetype = "dashed", color = "gray40", alpha = 0.8) +
  
  geom_text(data = labels_dose, aes(x = delta_effect, y = delta_cost, label = paste0("Dose ", dose), color = as.factor(dose)), 
            hjust = -0.1, vjust = 0.5, fontface = "bold", size = 3.5) +
  
  geom_text(data = labels_freq, aes(x = delta_effect, y = delta_cost, label = paste0("Freq ", frequency)), 
            color = "gray30", hjust = 0.5, vjust = -0.8, fontface = "italic", size = 3.5) +
  
  # geom_point(data = optimal_strategy, aes(x = delta_effect, y = delta_cost), 
  #            color = "darkred", size = 5, shape = 4, stroke = 2) +
  
  coord_cartesian(
    xlim = c(min(0, min(all_points$delta_effect), min(raw_data$delta_effect)), 
             max(all_points$delta_effect, raw_data$delta_effect) * 1.15),
    ylim = c(min(0, min(all_points$delta_cost), min(raw_data$delta_cost)), 
             max(all_points$delta_cost, raw_data$delta_cost) * 1.1)
  ) +
  
  scale_color_viridis_d(option = "plasma") +
  labs(
    title = "Smoothed Cost-Effective Strategy Mesh",
    subtitle = "Space-filling trial data with heavily penalized GAM splines (\u03b3 = 1.4).",
    x = "Incremental Effectiveness (\u0394e)",
    y = "Incremental Cost (\u0394c)"
    # caption = "Red dotted line indicates WTP threshold. Black lines indicate origin (0,0)."
  ) +
  theme_minimal() +
  theme(legend.position = "none") 

print(p)

ggsave(p, filename = "plots/ceplane_gam.png", height = 10, width = 10)
