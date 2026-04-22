################################################################################
##                                                                            ##
##  TASK 5                                                                    ##
##  Joint effect of stabilizing selection and trait matching on network       ##
##  structure                                                                 ##
##                                                                            ##
##  BACKGROUND                                                               ##
##  Two parameters jointly determine the structure of an STC network:        ##
##                                                                           ##
##  1. STABILISING SELECTION (alpha, the OU pull parameter)                  ##
##     Under the OU model at stationarity, trait values are drawn from:      ##
##       X ~ Normal(theta,  sigma2 / (2 * alpha))                            ##
##     High alpha -> small variance -> all species have similar traits ->    ##
##     many trait pairs overlap -> dense, non-selective network.             ##
##     Low alpha -> large variance -> traits spread widely -> only closely   ##
##     matched species interact -> sparse, modular network.                  ##
##     Note: alpha = 0 (pure BM) has no stationary distribution and is       ##
##     therefore excluded from this task.                                    ##
##                                                                           ##
##  2. TRAIT MATCHING (delta_max, upper bound of per-species trait range)    ##
##     In the STC rule, species i and j interact if:                         ##
##       |V_i - W_j|  <  0.5 * (delta_L_i + delta_H_j)                       ##
##     Each species is assigned a range delta drawn from                     ##
##       Uniform(delta_min, delta_max)                                       ##
##     Wide delta -> generalist (interacts with many partners).              ##
##     Narrow delta -> specialist (interacts only with close trait matches). ##
##     delta_max sets the ceiling of this variability across the community.  ##
##                                                                           ##
##  AVAILABLE METRICS (set metric_name below)                                ##
##  Any metric accepted by bipartite::networklevel(index = ...):             ##
##    "connectance"        -- proportion of realised links                   ##
##    "nestedness"         -- NODF nestedness                                ##
##    "modularity"         -- Q modularity                                   ##
##    "H2"                 -- network-level specialisation (0 = generalist)  ##
##    "links per species"  -- mean degree across both guilds                 ##
##  Run networklevel(web, index = "ALLBUTDD") on a test web to see all.      ##
##                                                                           ##
##                                                                            ##
################################################################################


# -------------------------------
# 0. Clean workspace
# -------------------------------
rm(list = ls())


# -------------------------------
# 1. Load required packages
# -------------------------------
library(ape)        
library(bipartite)  
library(ggplot2)    


# -------------------------------
# 2. Set seed
# -------------------------------
set.seed(123)  


# -------------------------------
# 3. Define global parameters
# -------------------------------

# Metric to evaluate network structure
metric_name <- "links per species"
# Alternatives:
# "connectance", "nestedness", "modularity", "H2"

# Network size
n_R <- 20  # Resource guild  (rows)
n_C <- 20  # Consumer guild  (columns)

# Number of replicates per parameter combination
n_rep <- 100

# Evolutionary noise (OU diffusion component)
sigma2 <- 1.0

# OU optima (same for both guilds → promotes overlap)
theta_R <- 10
theta_C <- 10

# Parameter grids
# Alpha values span weak→strong stabilising selection on a log scale, capturing the transition from high-variance (BM-like) to tightly constrained trait distributions (Var = sigma^2 / (2*alpha))
alpha_grid <- c(0, 0.25, 0.5, 1, 2, 5, 10)
# Controls strength of stabilising selection:
# low → high variance, high → tight clustering

delta_max_grid <- c(0.1, 0.25, 0.5, 0.75, 0.95)
delta_min <- 0.05
# Controls ecological generalism/specialism


# -------------------------------
# 4. Simulate phylogenies (fixed)
# -------------------------------

tree_R <- rcoal(n_R)
tree_C <- rcoal(n_C)

tree_R$tip.label <- sprintf("R_%03d", seq_len(n_R))
tree_C$tip.label <- sprintf("C_%03d", seq_len(n_C))

# IMPORTANT:
# Trees are fixed across all simulations.
# → isolates the effects of alpha and delta (no phylogenetic noise variation)


# -------------------------------
# 5. Simulation function
# -------------------------------

simulate_metric <- function(alpha_R, alpha_C,
                            delta_min, delta_max,
                            metric) {
  
  # ---- 5.1 Trait evolution (OU process) ----
  trait_R <- rTraitCont(tree_R,
                        model = if (alpha_R == 0) "BM" else "OU",
                        alpha = alpha_R,
                        sigma = sqrt(sigma2),
                        theta = theta_R)
  
  trait_C <- rTraitCont(tree_C,
                        model = if (alpha_C == 0) "BM" else "OU",
                        alpha = alpha_C,
                        sigma = sqrt(sigma2),
                        theta = theta_C)
  
  # OU interpretation:
  # variance at equilibrium ≈ sigma² / (2 * alpha)
  # → alpha directly controls trait spread
  
  
  # ---- 5.2 Species-specific tolerances ----
  delta_R <- runif(n_R, delta_min, delta_max)
  delta_C <- runif(n_C, delta_min, delta_max)
  
  # Each species gets its own niche width
  # → introduces heterogeneity in interaction potential
  
  
  # ---- 5.3 Build interaction matrix (STC) ----
  web <- outer(seq_len(n_R), seq_len(n_C),
               Vectorize(function(i, j)
                 as.integer(
                   abs(trait_R[i] - trait_C[j]) <=
                     0.5 * (delta_R[i] + delta_C[j])
                 )
               ))
  
  # Mechanistic rule:
  # interaction = trait overlap
  
  
  # ---- 5.4 Prevent isolated species ----
  
  while (any(rowSums(web) == 0) || any(colSums(web) == 0)) {
    
    # Fix isolated consumers (columns)
    for (j in which(colSums(web) == 0)) {
      web[sample(seq_len(n_R), 1), j] <- 1L
    }
    
    # Fix isolated resources (rows)
    for (i in which(rowSums(web) == 0)) {
      web[i, sample(seq_len(n_C), 1)] <- 1L
    }
  }  
  
  # ---- 5.5 Compute network metric ----
  val <- tryCatch(
    networklevel(web, index = metric),
    error = function(e) NA_real_
  )
  
  # Handles occasional failures in metric computation
  
  as.numeric(val[1])
}


# -------------------------------
# 6. Parameter  simulation
# -------------------------------

cat(sprintf("Running %d simulations...\n",
            length(alpha_grid) * length(delta_max_grid) * n_rep))


all_results <- do.call(rbind, lapply(alpha_grid, function(a) {
  do.call(rbind, lapply(delta_max_grid, function(dmax) {
    
    vals <- replicate(n_rep,
                      simulate_metric(
                        alpha_C = a,
                        alpha_R = a,
                        delta_min = delta_min,
                        delta_max = dmax,
                        metric = metric_name
                      ))
    
    data.frame(
      alpha = a,
      delta_max = dmax,
      replicate = seq_along(vals),
      value = vals
    )
  }))
}))
cat("Done.\n")


# -------------------------------
# 6. Plotting
# -------------------------------

# Create a matrix of mean values for each (alpha, delta_max) combination
# Rows = alpha values, Columns = delta_max values
grid <- with(all_results,
             tapply(value, list(alpha, delta_max), mean))

# Convert matrix into a long-format data frame for ggplot
# as.table() converts matrix → table, then → data.frame
grid_results <- as.data.frame(as.table(grid))

# Rename columns into meaningful variable names
colnames(grid_results) <- c("alpha", "delta_max", "mean_val")

# Convert alpha into a factor to enforce correct ordering on y-axis
# Ensures heatmap rows follow the predefined alpha_grid sequence
grid_results$alpha_label <- factor(grid_results$alpha,
                                   levels = alpha_grid)

# Convert delta_max into a factor to enforce correct ordering on x-axis
# Ensures heatmap columns follow the predefined delta_max_grid sequence
grid_results$delta_label <- factor(grid_results$delta_max,
                                   levels = delta_max_grid)

# Heatmap visualization of mean network metric across parameter space
ggplot(grid_results,
       aes(x = delta_label,
           y = alpha_label,
           fill = mean_val)) +
  
  # Draw heatmap tiles for each parameter combination
  geom_tile(color = "white") +
  
  # Overlay numeric values on each tile for interpretability
  geom_text(aes(label = round(mean_val, 2)),
            size = 4, color = "white") +
  
  # Diverging colour scale to highlight low vs high metric values
  # midpoint set to median to center the colour gradient
  scale_fill_gradient2(
    low = "blue",
    mid = "lightyellow",
    high = "red",
    midpoint = median(grid_results$mean_val, na.rm = TRUE),
    name = metric_name
  ) +
  
  # Axis labels and plot title
  labs(
    title = "TASK 5 - Joint effect of stabilising selection and trait matching",
    x = "Trait tolerance (delta_max)",
    y = "Stabilising selection strength (alpha)"
  ) +
  
  # Clean theme for publication-quality figure
  theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),        # remove background gridlines
    plot.title = element_text(face = "bold")  # emphasize title
  )