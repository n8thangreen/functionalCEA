# functional cost-effectiveness analysis script

# 1. Setup and Libraries
# Ensure 'fda' and 'ggplot2' are installed
library(fda)
library(ggplot2)

# ---------------------------------------------------------
# STEP 1: Generate "Fake Data" (Simulating the Grey Points)
# ---------------------------------------------------------
# We simulate a continuous intervention (e.g., dosage) 
# to represent the "potentially infinitely many levels"[cite: 23].

set.seed(123)
n_obs <- 100 # Number of simulated trial participants/observations
intervention_level <- sort(runif(n_obs, 0, 10)) # Continuous scale [cite: 27]

# Define true underlying functions (The unknown solid line) [cite: 23]
# Effectiveness: Diminishing returns (logarithmic shape)
true_effect <- 2 * log(intervention_level + 1) 
# Cost: Exponential increase (costs rise faster than effects)
true_cost <- 0.5 * intervention_level^1.5      

# Add random noise to create the "grey points... indicating uncertainty" [cite: 24]
observed_effect <- true_effect + rnorm(n_obs, sd = 0.3)
observed_cost   <- true_cost + rnorm(n_obs, sd = 1.5)

# Store in a data frame for plotting later
raw_data <- data.frame(intervention_level, observed_effect, observed_cost)

# ---------------------------------------------------------
# STEP 2: The FDA Approach (Creating the Continuous Object)
# ---------------------------------------------------------
# This step fulfills the vision of using FDA to estimate the 
# functional object underneath the observed data[cite: 53].

# A. Define the Basis System
# We use B-splines as mentioned in your approach[cite: 54].
# 'nbasis' controls the flexibility (smoothness) of the curve.
# rangeval covers the domain of our intervention (0 to 10).
basis_obj <- create.bspline.basis(rangeval = c(0, 10), nbasis = 8, norder = 4)

# B. Smooth the Data (Fitting the Model)
# We fit the Cost and Effectiveness functions separately against the intervention.
# This treats the data as "smooth functions rather than just a collection of discrete points"[cite: 63].
cost_fd_obj   <- smooth.basis(intervention_level, observed_cost, basis_obj)$fd
effect_fd_obj <- smooth.basis(intervention_level, observed_effect, basis_obj)$fd

# C. Evaluate the Continuous Functions
# Now we can query the model at ANY point, not just the observed ones.
# This represents the "infinite dimensional" nature of the intervention[cite: 51].
eval_points <- seq(0, 10, length.out = 200) # High resolution grid
fitted_cost <- eval.fd(eval_points, cost_fd_obj)
fitted_effect <- eval.fd(eval_points, effect_fd_obj)

df_fitted <- data.frame(
  intervention = eval_points,
  fit_cost = fitted_cost,
  fit_effect = fitted_effect
)

# ---------------------------------------------------------
# STEP 3: Derivatives & Sensitivity (Optional but Powerful)
# ---------------------------------------------------------
# Calculating the first derivative to find the "rate of change".
# This identifies regions where cost-effectiveness is sensitive[cite: 60].

# The deriv.fd function makes this trivial in the FDA package
cost_deriv   <- eval.fd(eval_points, cost_fd_obj, Lfdobj = 1)
effect_deriv <- eval.fd(eval_points, effect_fd_obj, Lfdobj = 1)

# Incremental Cost Effectiveness Ratio (Instantaneous ICER)
# d(Cost) / d(Effect)
instant_icer <- cost_deriv / effect_deriv

# ---------------------------------------------------------
# STEP 4: Visualisation (Recreating Figure 1)
# ---------------------------------------------------------
# Visualizing the "black curve" passing through the scatter data.

# Define Willingness to Pay (WTP) slope (e.g., £20k per unit of effect)
wtp_slope <- 5 

p <- ggplot() +
  # 1. The "Grey Points" (Raw Data) [cite: 24]
  geom_point(data = raw_data, aes(x = observed_effect, y = observed_cost), 
             color = "grey", alpha = 0.5) +
  
  # 2. The "Black Curve" (FDA Fitted Model) 
  # Note: We plot Fitted Cost vs Fitted Effect
  geom_path(data = df_fitted, aes(x = fit_effect, y = fit_cost), 
            color = "black", size = 1.2) +
  
  # 3. The WTP Line (Diagonal) [cite: 25]
  geom_abline(intercept = 0, slope = wtp_slope, linetype = "dashed", color = "red") +
  
  # Labels and Formatting
  labs(
    title = "Continuous Cost-Effectiveness Plane (FDA Prototype)",
    x = "Incremental Effectiveness (Delta e)",
    y = "Incremental Cost (Delta c)",
    caption = "Black line represents the FDA smoothed strategy space"
  ) +
  theme_minimal()

print(p)
