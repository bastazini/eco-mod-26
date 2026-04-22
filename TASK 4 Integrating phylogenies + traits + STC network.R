################################################################################
##                                                                            ##
##  TASK 4                                                                    ##
##  Integrating phylogenies + traits + Single Trait complementary models      ##
##                                                                            ##
##  BACKGROUND                                                                ##
##  Two guilds (L = pollinators, H = plants) evolve a single continuous       ##
##  trait along independent phylogenies under an Ornstein-Uhlenbeck (OU)      ##
##  process. Interactions are determined by the Single-Trait                  ##
##  Complementarity (STC) rule: species i and j interact if their trait       ##
##  means are within a fixed tolerance delta:                                 ##
##                                                                            ##
##                                                                            ##
##                                                                            ##
##  PARAMETERS TO EXPLORE                                                     ##
##  alpha_R, alpha_C -- OU pull for each guild (0 = BM, 10 = strong pull)     ##
##  sigma2           -- BM variance component                                 ##
##  delta            -- fixed interaction tolerance (controls connectance)    ##
##                                                                            ##
################################################################################


# -------------------------------
# 0. Clean workspace
# -------------------------------
# Ensures a fresh environment (no leftover objects).
rm(list = ls())


# -------------------------------
# 1. Load required packages
# -------------------------------
# 'ape' provides phylogenetic tools and trait simulation functions.
library(ape)   


# -------------------------------
# 2. Set seed
# -------------------------------
# Guarantees reproducibility of trees and trait simulations.
set.seed(12)


# -------------------------------
# 3. Define parameters
# -------------------------------

# Number of species in each guild
n_R <- 10   # "R" guild (e.g., plants/resources)
n_C <- 10   # "C" guild (e.g., pollinators/consumers)

# OU process parameters:
# alpha = strength of stabilizing selection (pull toward optimum)
alpha_R <- 10   # strong pull → traits cluster near theta
alpha_C <- 10

# sigma² = stochastic variance (Brownian component)
sigma2 <- 0.8

# theta = optimal trait value (same for both guilds here)
theta <- 10  

# Within-species trait variability (niche width)
# Represents tolerance around the mean trait
delta_R <- runif(n_R, 0.05, 0.1)
delta_C <- runif(n_C, 0.05, 0.1)


# -------------------------------
# 4. Simulate phylogenies
# -------------------------------

# rcoal() generates ultrametric trees under a coalescent process
# - All tips are equidistant from the root
# - Suitable for trait evolution models

tree_R <- rcoal(n_R)
tree_C <- rcoal(n_C)

# Assign readable tip labels
tree_R$tip.label <- sprintf("R_%03d", seq_len(n_R))
tree_C$tip.label <- sprintf("C_%03d", seq_len(n_C))


# -------------------------------
# 5. Simulate OU traits
# -------------------------------

# rTraitCont simulates continuous trait evolution along trees
# Model choice:
# - If alpha = 0 → Brownian Motion (no stabilizing selection)
# - If alpha > 0 → OU process (mean-reverting)

trait_R <- rTraitCont(tree_R,
                      model = if (alpha_R == 0) "BM" else "OU",
                      alpha = alpha_R,
                      sigma = sqrt(sigma2),  # SD, not variance
                      theta = theta)

trait_C <- rTraitCont(tree_C,
                      model = if (alpha_C == 0) "BM" else "OU",
                      alpha = alpha_C,
                      sigma = sqrt(sigma2),
                      theta = theta)

# Interpretation:
# - Traits evolve along phylogenies → phylogenetic signal emerges
# - High alpha → traits tightly clustered around theta
# - Low alpha → more divergence across lineages


# -------------------------------
# 6. Build interaction matrix (STC)
# -------------------------------

# Implements:
# I_ij = 1 if |V_i - W_j| <= tolerance

# Uses 'outer()' to compute all pairwise combinations efficiently
# Vectorize() ensures function operates element-wise

web <- outer(seq_len(n_R), seq_len(n_C),
             FUN = Vectorize(function(i, j)
               as.integer(
                 abs(trait_R[i] - trait_C[j]) <=
                   0.5 * (delta_R[i] + delta_C[j])
               )))

# Assign row/column names for clarity
dimnames(web) <- list(names(trait_R), names(trait_C))

# Concept:
# This is a deterministic trait-matching network derived from evolution


# -------------------------------
# 7. Patch isolated species
# -------------------------------

# Ensures no species is completely disconnected (degree ≥ 1)

# Fix consumers with no links
for (j in which(colSums(web) == 0)) {
  # Find closest resource in trait space
  #closest_i <- which.min(abs(trait_L - trait_H[j]))
  #web[closest_i, j] <- 1L
  web[sample(seq_len(n_R), 1), j] <- 1L ##alternatively chose at random 

}

# Fix resources with no links
for (i in which(rowSums(web) == 0)) {
  # Find closest consumer
  #closest_j <- which.min(abs(trait_H - trait_L[i]))
  #web[i, closest_j] <- 1L
  web[i, sample(seq_len(n_C), 1)] <- 1L ##alternatively chose at random 

}



# Print network summary
cat(sprintf("Network: %d x %d  |  links = %d  |  connectance = %.3f\n",
            n_R, n_C, sum(web), sum(web) / (n_R * n_C)))

# Interpretation:
# - Connectance = proportion of realized interactions
# - Influenced by delta and trait dispersion


# -------------------------------
# 8. Define trait colour scale
# -------------------------------

# Build a continuous color gradient:
# Blue (low) → Yellow (mid) → Red (high trait values)
trait_range <- range(c(trait_R, trait_C))

colour_ramp <- colorRampPalette(
  c("#2166ac", "#ffffbf", "#d73027")
)(100)

# Map trait values to colors
trait_to_col <- function(x) {
  idx <- cut(x,
             breaks = seq(trait_range[1], trait_range[2], length.out = 101),
             labels = FALSE,
             include.lowest = TRUE)
  colour_ramp[idx]
}

cols_R <- trait_to_col(trait_R)
cols_C <- trait_to_col(trait_C)


# -------------------------------
# 10. Plot multi-panel visualization
# -------------------------------

# Layout structure:
# [1] parameters        | [2] H phylogeny
# [3] L phylogeny      | [4] interaction matrix

layout(matrix(c(1, 2, 3, 4), nrow = 2, ncol = 2),
       widths = c(1.2, 3), heights = c(2, 3))


# Panel 1: Parameter summary
par(mar = c(0, 0, 0, 0))
plot.new()
text(0.05, 0.5,
     paste0("alpha(L) = ", alpha_R,
            "\nalpha(H) = ", alpha_C,
            "\nsigma2 = ", sigma2,
            "\ntheta = ", theta,
            "\nC = ", round(sum(web) / (n_R * n_C), 2)),
     adj = c(0, 0.5), cex = 1.0, family = "mono")


# Panel 2: C phylogeny (consumers)
par(mar = c(0, 0, 1, 1))
plot(tree_C, direction = "rightwards",
     show.tip.label = FALSE, edge.width = 2)

# Add colored trait points at tips
points(x = rep(max(node.depth.edgelength(tree_C)), n_C),
       y = match(names(trait_C), tree_C$tip.label),
       pch = 21, bg = cols_C, col = "black", cex = 1.8)


# Panel 3: R phylogeny (resources)
par(mar = c(1, 1, 0, 0))
plot(tree_R, direction = "downwards",
     show.tip.label = FALSE, edge.width = 2)

points(x = match(names(trait_R), tree_R$tip.label),
       y = rep(0, n_R),
       pch = 21, bg = cols_R, col = "black", cex = 1.8)


# Panel 4: Interaction matrix
par(mar = c(1, 0, 0, 1))
image(x = seq_len(n_R),
      y = seq_len(n_C),
      z = web,
      col = c("white", "#1a3a5c"),
      axes = FALSE)

# Draw border
box()


# -------------------------------
# Reset plotting defaults
# -------------------------------
layout(1)
par(mar = c(5.1, 4.1, 4.1, 2.1))

###saving the work
save.image("script4_workspace.RData")