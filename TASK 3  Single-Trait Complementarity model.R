################################################################################
##                                                                            ##
##  TASK 3                                                                    ##
##  The Single-Trait Complementarity model -- baseline network, interaction   ##
## matrix and bipartite graph                                                 ##
##                                                                            ##
##  BACKGROUND                                                                ##
##  The Single-Trait Complementarity model (Santamaria & Rodriguez-Girones    ##
##  2007) defines interaction between pollinator i and plant j as:            ##
##                                                                            ##
##    interact  <=>  |V_i - W_j|  <  0.5 * (delta_L_i + delta_H_j)            ##
##                                                                            ##
##  where V_i and W_j are trait means and dV_i, dW_j are trait ranges.        ##
##  Here dV = dW = d_range for all species (symmetric, fixed range).          ##
################################################################################


# -------------------------------
# 0. Clean workspace
# -------------------------------
rm(list = ls())


# -------------------------------
# 1. Load required packages
# -------------------------------
require(bipartite)


# -------------------------------
# 2. Set random seed (reproducibility)
# -------------------------------
# Fixes the random number generator so results are identical
# across runs. Essential for simulations and debugging.
set.seed(123)


# -------------------------------
# 3. Define number of species
# -------------------------------

# Number of resource species (e.g., plants)
n_resource <- 20

# Number of consumer species (e.g., pollinators)
n_consumer <- 20


# -------------------------------
# 4. Generate trait values
# -------------------------------

# Assign each species a mean trait value drawn from a uniform distribution.
# Trait space is 1-dimensional and bounded between 0 and 10.

# Resource traits (V_i)
V <- runif(n_resource, min = 0, max = 1)

# Consumer traits (W_j)
W <- runif(n_consumer, min = 0, max = 1)



# -------------------------------
# 5. Generate trait variability (niche width)
# -------------------------------

# Each species is assigned a "tolerance range" (niche width)
# around its mean trait value.

# Resource niche widths (dV_i)
delta_V <- runif(n_resource, min = 0, max = 0.1)

# Consumer niche widths (dW_j)
delta_W <- runif(n_consumer, min = 0, max = 0.1)

# Interpretation:
# - Small values → specialists (narrow niche)
# - Large values → generalists (broad niche)


# -------------------------------
# 6. Initialize interaction matrix
# -------------------------------

# Create an empty bipartite adjacency matrix:
# Rows = resources (plants)
# Columns = consumers (pollinators)
#
# Entry (i, j):
# 0 → no interaction
# 1 → interaction present
web <- matrix(0, nrow = n_resource, ncol = n_consumer)


# -------------------------------
# 7. Apply complementarity rule
# -------------------------------

# Loop over all possible species pairs
for (i in 1:n_resource) {
  for (j in 1:n_consumer) {
    
    # Compute absolute distance between trait means
    # |V_i - W_j|
    trait_distance <- abs(V[i] - W[j])
    
    # Compute interaction tolerance threshold:
    # (dV_i + dW_j) / 2
    # This represents the combined niche overlap allowance
    tolerance <- 0.5* (delta_V[i] + delta_W[j])
    
    # Complementarity condition:
    # Interaction occurs if trait distance is small enough
    if (trait_distance <= tolerance) {
      
      # Assign interaction (binary presence)
      web[i, j] <- 1
    }
  }
}

# Conceptual summary:
# - Species interact when their traits overlap sufficiently
# - This creates a structured (non-random) network
# - The structure depends on both trait positions AND niche widths


# -------------------------------
# 8. Visualize as adjacency matrix
# -------------------------------

# Displays the interaction matrix as an image:
# - Rows = resources
# - Columns = consumers
# - Black cells = interactions
# - White cells = no interaction
image(web,
      main = "TASK 3 - Bipartite Interaction Matrix",
      xlab = "Consumers",
      ylab = "Resources",
      col = c("white", "black"))

# Interpretation:
# - Clusters indicate trait matching zones
# - Sparse vs dense patterns reflect specialization/generalization


# -------------------------------
# 9. Visualize as bipartite graph
# -------------------------------

# Plots the network as a bipartite graph:
# - Lower level: resources
# - Upper level: consumers
# - Links represent interactions
plotweb(web)

# Interpretation:
# - Reveals network structure visually
# - Helps identify:
#   * generalists (many links)
#   * specialists (few links)
#   * modularity or nestedness patterns

###saving the work
save.image("script3_workspace.RData")