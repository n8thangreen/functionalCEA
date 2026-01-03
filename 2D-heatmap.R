library(ggplot2)
library(mgcv)   # Standard package for 2D smoothing (splines)
library(viridis)

# ---------------------------------------------------------
# STEP 1: Simulate 2D Trial Data (Time & Dose)
# ---------------------------------------------------------
set.seed(101)
n_obs <- 300

# Randomly assign patients to different Doses and Times
# Dose: 0 to 100 mg
# Time: 0 to 52 weeks
dose <- runif(n_obs, 0, 100)
time <- runif(n_obs, 0, 52)

# Define "True" Underlying Surfaces
# Effectiveness: Increases with Dose and Time, but saturates (diminishing returns)
true_effect <- 5 * (1 - exp(-0.02 * dose)) * (1 - exp(-0.05 * time))

# Cost: Increases linearly with Time, but quadratically with Dose (side effects management?)
true_cost <- (2 * time) + (0.05 * dose^2) + (0.1 * time * dose)

# Add noise (measurement error/uncertainty)
obs_effect <- true_effect + rnorm(n_obs, sd = 0.5)
obs_cost   <- true_cost + rnorm(n_obs, sd = 10)

trial_data <- data.frame(dose, time, obs_effect, obs_cost)

# ---------------------------------------------------------
# STEP 2: Fit 2D Smooth Models (The "FDA/Non-Parametric" Step)
# ---------------------------------------------------------
# We use Tensor Product Splines (te) to model the surface
# This represents the "multidimensional continuous interventions" 

fit_effect <- gam(obs_effect ~ te(dose, time, k = 5), data = trial_data)
fit_cost   <- gam(obs_cost   ~ te(dose, time, k = 5), data = trial_data)

# ---------------------------------------------------------
# STEP 3: Predict Over a Continuous Grid (The "Strategy Space")
# ---------------------------------------------------------
# Create a fine grid of all possible combinations
dose_seq <- seq(0, 100, length.out = 100)
time_seq <- seq(0, 52, length.out = 100)
grid_data <- expand.grid(dose = dose_seq, time = time_seq)

# Predict Cost and Effect for every combination
grid_data$pred_effect <- predict(fit_effect, newdata = grid_data)
grid_data$pred_cost   <- predict(fit_cost, newdata = grid_data)

# ---------------------------------------------------------
# STEP 4: Calculate Net Monetary Benefit (NMB)
# ---------------------------------------------------------
wtp <- 150 # Willingness To Pay threshold

# NMB = (Effectiveness * WTP) - Cost
grid_data$nmb <- (grid_data$pred_effect * wtp) - grid_data$pred_cost

# ---------------------------------------------------------
# STEP 5: Visualize the 2D Heatmap
# ---------------------------------------------------------
ggplot(grid_data, aes(x = dose, y = time)) +
  
  # A. The Heatmap (NMB Surface)
  # Fill color represents the value (NMB)
  geom_tile(aes(fill = nmb)) +
  
  # B. Color Scale
  # Positive values (Purple/Orange) = Cost Effective
  # Negative values (Black/Dark) = Not Cost Effective
  scale_fill_viridis(option = "magma", name = "Net Monetary\nBenefit (NMB)") +
  
  # C. The Decision Boundary (Contour Line where NMB = 0)
  # This separates the cost-effective region from the non-cost-effective region
  geom_contour(aes(z = nmb), breaks = 0, color = "white", size = 1.5, linetype = "solid") +
  
  # D. Annotations
  annotate("text", x = 20, y = 45, label = "Cost-Effective\nRegion", 
           color = "white", fontface = "bold") +
  annotate("text", x = 80, y = 10, label = "NOT\nCost-Effective", 
           color = "white", alpha = 0.7) +
  
  # E. Optimal Strategy Point (Max NMB)
  geom_point(data = grid_data[which.max(grid_data$nmb), ], 
             aes(x = dose, y = time), color = "green", size = 4, shape = 18) +
  
  labs(
    title = "2D Strategy Space: Dose vs. Time",
    subtitle = "White line = Decision Boundary (NMB = 0). Green diamond = Optimal Strategy.",
    x = "Dose (mg)",
    y = "Treatment Duration (Weeks)"
  ) +
  theme_minimal() +
  coord_cartesian(expand = FALSE)
