rm(list = ls())

library(ape)
library(bipartite)
library(scatterplot3d)

set.seed(123)

# -------------------------------
# PARAMETERS (UNCHANGED STRUCTURE)
# -------------------------------

metric_name <- "links per species"

n_rep <- 50  # reduce slightly for runtime

sigma2 <- 1.0
theta_R <- 10
theta_C <- 10

alpha_grid <- c(0.1, 0.25, 0.5, 1, 2, 5, 10)
delta_max_grid <- c(0.05, 0.25, 0.5, 0.75, 0.95)
delta_min <- 0.05

# -------------------------------
# SIMULATION FUNCTION 
# -------------------------------

simulate_metric <- function(alpha, delta_max) {
  
  # RANDOM INITIAL RICHNESS PER RUN
  n_R <- sample(5:20, 1)
  n_C <- sample(5:20, 1)
  
  # rebuild trees each run (necessary!)
  tree_R <- rcoal(n_R)
  tree_C <- rcoal(n_C)
  
  # traits
  trait_R <- rTraitCont(tree_R,
                        model = "OU",
                        alpha = alpha,
                        sigma = sqrt(sigma2),
                        theta = theta_R)
  
  trait_C <- rTraitCont(tree_C,
                        model = "OU",
                        alpha = alpha,
                        sigma = sqrt(sigma2),
                        theta = theta_C)
  
  # niche widths
  delta_R <- runif(n_R, delta_min, delta_max)
  delta_C <- runif(n_C, delta_min, delta_max)
  
  # interaction matrix
  web <- outer(seq_len(n_R), seq_len(n_C),
               Vectorize(function(i, j)
                 as.integer(
                   abs(trait_R[i] - trait_C[j]) <=
                     0.5 * (delta_R[i] + delta_C[j])
                 )
               ))
  
  # extinction filtering
  web <- web[rowSums(web) > 0, , drop = FALSE]
  web <- web[, colSums(web) > 0, drop = FALSE]
  
  if (nrow(web) == 0 || ncol(web) == 0) {
    return(c(metric = NA, richness = 0))
  }
  
  # metric
  val <- tryCatch(
    networklevel(web, index = metric_name),
    error = function(e) NA_real_
  )
  
  richness <- nrow(web) + ncol(web)
  
  return(c(metric = as.numeric(val[1]),
           richness = richness))
}

# -------------------------------
# RUN SIMULATIONS
# -------------------------------

results <- data.frame()

for (a in alpha_grid) {
  for (d in delta_max_grid) {
    
    sims <- replicate(n_rep, simulate_metric(a, d))
    
    df <- data.frame(
      alpha = a,
      delta_max = d,
      metric = sims["metric", ],
      richness = sims["richness", ]
    )
    
    results <- rbind(results, df)
  }
}

results <- results[complete.cases(results), ]

# -------------------------------
# 3D PLOT
# -------------------------------

scatterplot3d(
  x = results$alpha,
  y = results$delta_max,
  z = results$metric,
  color = results$richness,
  pch = 16,
  main = "Network metric",
  xlab = "Stabilising selection (alpha)",
  ylab = "Trait matching (delta_max)",
  zlab = metric_name
)
