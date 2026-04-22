###############################################################################
##                                                                            ##
##  TASK 2                                                                    ##
##                                                                            ##
##                                                                            ##
##  BACKGROUND                                                                ##
##  BM: trait increments are i.i.d. N(0, sigma2). Variance grows without      ##
##  bound as sigma2 * t. The trajectory is a random walk with no attractor.   ##
##                                                                            ##
##  OU: a deterministic pull towards optimum theta is added:                  ##
##    X(t) = X(t-1) + alpha*(theta - X(t-1)) + N(0, sigma2)                   ##
##  alpha controls the strength of stabilising selection. Large alpha ->      ##
##  strong pull, trait stays near theta. alpha = 0 recovers BM.               ##
##                                                                            ##
##  We simulate 10 BM trajectories with increasing sigma2 (red palette) and   ##
##  10 OU trajectories with increasing alpha at fixed sigma2 (blue palette).  ##
##                                                                            ##
################################################################################


# -------------------------------
# 0. Clean workspace
# -------------------------------
rm(list = ls())


# -------------------------------
# 1. Set random seed
# -------------------------------
set.seed(12)


# -------------------------------
# 2. Define simulation parameters
# -------------------------------

# Number of time steps per trajectory
n_steps <- 100

# Number of trajectories per model (BM and OU)
n_traj <- 10     

# OU optimum (equilibrium trait value)
theta <- 0         


# -------------------------------
# 3. Define parameter gradients
# -------------------------------

# BM: increasing variance per time step
# Controls how "fast" traits diffuse
sigma2_bm <- seq(0.02, 0.15, length.out = n_traj)

# OU: increasing strength of stabilising selection
# Controls how strongly traits are pulled toward theta
alpha_ou <- seq(0.05, 1, length.out = n_traj)

# OU: fixed stochastic variance component
sigma2_ou <- 0.1


# -------------------------------
# 4. Initialize storage matrix
# -------------------------------

# Matrix to store all trajectories
# Columns:
#   1:n_traj        → BM trajectories
#   (n_traj+1):end  → OU trajectories
traj <- matrix(0, nrow = n_steps, ncol = n_traj * 2)


# -------------------------------
# 5. Simulate BM and OU processes
# -------------------------------

for (i in seq_len(n_traj)) {
  
  # ---- BM process ----
  
  # Generate independent normal increments:
  # mean = 0 → no directional trend
  # variance = sigma² → controls spread
  #
  # cumsum() converts increments into a trajectory
  # → classic random walk
  traj[, i] <- cumsum(
    rnorm(n_steps, mean = 0, sd = sqrt(sigma2_bm[i]))
  )
  
  
  # ---- OU process ----
  
  # Initialize starting trait value
  x <- 0  
  traj[1, i + n_traj] <- x
  
  # Simulate over time 
  for (t in 2:n_steps) {
    
    # OU update equation:
    # x(t) = x(t-1)
    #        + alpha * (theta - x(t-1))   [deterministic pull]
    #        + noise                     [stochastic component]
    
    x <- x +
      alpha_ou[i] * (theta - x) +   # stabilizing selection
      rnorm(1, mean = 0, sd = sqrt(sigma2_ou))  # random fluctuation
    
    # Store value
    traj[t, i + n_traj] <- x
  }
}

# Conceptual difference:
# - BM: purely stochastic → no preferred trait value
# - OU: deterministic + stochastic → mean-reverting behavior


# -------------------------------
# 6. Define color palettes
# -------------------------------

# Color gradients encode parameter strength:
# - Light colors → weak parameter values
# - Dark colors → strong parameter values

# BM trajectories (red gradient)
cols_bm <- colorRampPalette(c("#fcbba1", "#a50f15"))(n_traj)

# OU trajectories (blue gradient)
cols_ou <- colorRampPalette(c("#c6dbef", "#08306b"))(n_traj)


# -------------------------------
# 7. Plot trajectories
# -------------------------------

# Expand plotting region to fit legend
par(xpd = TRUE, mar = c(5, 4, 4, 10))

# Plot all trajectories simultaneously
matplot(traj,
        type = "l",                      # line plot
        col  = c(cols_bm, cols_ou),     # combine palettes
        lwd  = 2,                       # thicker lines
        lty  = 1,
        xlab = "Time (generations)",
        ylab = "Trait value",
        main = "Task 2 -- BM (red) vs OU (blue): trait trajectories")

# Interpretation:
# - Left half (red): BM trajectories diverge over time
# - Right half (blue): OU trajectories fluctuate around theta


# -------------------------------
# 8. Add OU optimum reference line
# -------------------------------

# Draw horizontal line at theta
segments(x0 = 1, x1 = n_steps,
         y0 = theta, y1 = theta,
         lty = 2, col = "black", lwd = 3)

# This line represents the evolutionary optimum


# -------------------------------
# 9. Add legend
# -------------------------------

legend("topright",
       inset = c(-0.35, 0),
       legend = c(
         paste0("BM  sigma2 = ", round(sigma2_bm, 2)),
         paste0("OU  alpha = ",  round(alpha_ou,  2))
       ),
       col    = c(cols_bm, cols_ou),
       lty    = 2,
       lwd    = 2,
       bty    = "n",
       cex    = 0.7,
       title  = "Model and parameter")

###saving the work
save.image("script2_workspace.RData")
