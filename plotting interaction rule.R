# Trait means and ranges
Vi <- 5     # plant trait mean
Wj <- 4      # pollinator trait mean
delta_i <- .5
delta_j <- .5

# Compute limits
plant_range <- c(Vi - delta_i/2, Vi + delta_i/2)
poll_range  <- c(Wj - delta_j/2, Wj + delta_j/2)

# Plot setup
plot(NULL, xlim = c(0, 10), ylim = c(0, 2),
     yaxt = "n", ylab = "", xlab = "Trait value",
     main = "Trait Matching Rule")

# Draw ranges as segments
segments(plant_range[1], 1, plant_range[2], 1, lwd = 6, col = "forestgreen")
segments(poll_range[1], 0.8, poll_range[2], 0.8, lwd = 6, col = "orange")

# Add means
points(Vi, 1, pch = 19, col = "darkgreen")
points(Wj, 0.8, pch = 19, col = "darkorange")

# Labels
text(Vi, 1.2, "Vi", col = "darkgreen")
text(Wj, 1.0, "Wj", col = "darkorange")

# Check interaction rule
interaction <- abs(Vi - Wj) < 0.5 * (delta_i + delta_j)

# Title annotation
mtext(paste("Interaction =", ifelse(interaction, 1, 0)))


